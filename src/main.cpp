// CLI entry point for stochastic cyclic inventory routing with supply
// uncertainty (column generation, set-partitioning MIP, producer MDP VI, simulation).
#include "scirp/core/column_generator.hpp"
#include "scirp/core/instance.hpp"
#include "scirp/core/io_utils.hpp"
#include "scirp/core/normal_math.hpp"
#include "scirp/core/parameters.hpp"
#include "scirp/core/schedules.hpp"
#include "scirp/solvers/producer_mdp.hpp"
#include "scirp/solvers/set_partitioning.hpp"

#include <cstdlib>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{

struct CliOptions
{
	std::string method = "grid";
	std::size_t customers = 10;
	std::size_t week_days = 10;
	int increment = 14;
	std::size_t instances = 1;
	std::size_t seed = 1;
	std::size_t sim_periods = 25'000'000;
	bool save_outputs = false;
	bool show_help = false;
};

void printUsage(const char *prog)
{
	std::cout << "Usage: " << prog << " [options]\n\n"
	          << "Options:\n"
	          << "  --method <name>      grid | exact (default: grid)\n"
	          << "  --customers <N>      Number of customers (default: 10)\n"
	          << "  --week-days <L>      Cycle length in days (default: 10)\n"
	          << "  --increment <D>      Producer inventory discretization step (default: 14)\n"
	          << "  --instances <M>      Number of instances to run (default: 1)\n"
	          << "  --seed <S>           Starting RNG seed / instance index (default: 1)\n"
	          << "  --sim-periods <P>    Simulation horizon (default: 25000000)\n"
	          << "  --save-outputs       Append summary rows to output text files\n"
	          << "  --help               Show this help message\n";
}

std::string requireValue(int argc, char *argv[], int &i, const std::string &flag)
{
	if (i + 1 >= argc)
	{
		throw std::invalid_argument("Missing value for " + flag);
	}
	return argv[++i];
}

CliOptions parseArgs(int argc, char *argv[])
{
	CliOptions opts;
	for (int i = 1; i < argc; ++i)
	{
		const std::string arg = argv[i];
		if (arg == "--help" || arg == "-h")
		{
			opts.show_help = true;
			return opts;
		}
		else if (arg == "--method")
		{
			opts.method = requireValue(argc, argv, i, arg);
		}
		else if (arg == "--customers")
		{
			opts.customers = static_cast<std::size_t>(std::stoul(requireValue(argc, argv, i, arg)));
		}
		else if (arg == "--week-days")
		{
			opts.week_days = static_cast<std::size_t>(std::stoul(requireValue(argc, argv, i, arg)));
		}
		else if (arg == "--increment")
		{
			opts.increment = std::stoi(requireValue(argc, argv, i, arg));
		}
		else if (arg == "--instances")
		{
			opts.instances = static_cast<std::size_t>(std::stoul(requireValue(argc, argv, i, arg)));
		}
		else if (arg == "--seed")
		{
			opts.seed = static_cast<std::size_t>(std::stoul(requireValue(argc, argv, i, arg)));
		}
		else if (arg == "--sim-periods")
		{
			opts.sim_periods = static_cast<std::size_t>(std::stoull(requireValue(argc, argv, i, arg)));
		}
		else if (arg == "--save-outputs")
		{
			opts.save_outputs = true;
		}
		else
		{
			throw std::invalid_argument("Unknown option: " + arg);
		}
	}
	return opts;
}

} // namespace

int main(int argc, char *argv[])
{
	try
	{
		const CliOptions opts = parseArgs(argc, argv);
		if (opts.show_help)
		{
			printUsage(argv[0]);
			return EXIT_SUCCESS;
		}

		const std::vector<double> exp_coef{0.0, 0.0001, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0};
		const std::vector<double> var_coef{0.0, 0.0001, 0.5, 1.0, 1.5, 2.0, 2.5};
		const auto catalog = scirp::generateSchedules(opts.week_days);
		GRBEnv env;

		for (std::size_t idx = 0; idx < opts.instances; ++idx)
		{
			const std::size_t inst_id = opts.seed + idx;
			std::mt19937 gen(static_cast<std::mt19937::result_type>(inst_id));
			std::uniform_real_distribution<> std_unif(0.0, 1.0);

			const auto inst = scirp::generateInstance(opts.customers, opts.week_days, gen, std_unif);
			const auto params = scirp::ModelParams::paperDefault().scaledFor(opts.customers, opts.week_days);
			const double gamma_z = scirp::normalQuantile(params.gamma);

			const auto stocks = scirp::precomputeStocks(inst.exp_dem, inst.var_dem, params.alpha, params.u_bar);
			const auto subsets =
			  scirp::precomputeFeasibleSubsets(opts.customers, inst.dist, inst.exp_dem, inst.var_dem, gamma_z, params.Q);
			const auto pool =
			  scirp::precomputeColumns(subsets, stocks, inst.exp_dem, inst.var_dem, params, catalog, opts.week_days);

			const std::string tag = std::to_string(opts.customers) + "_" + std::to_string(opts.week_days);

			if (opts.method == "exact")
			{
				const auto sp = scirp::solveSetPartitioningExact(env, pool);
				const auto vi =
				  scirp::solveProducerValueIteration(static_cast<int>(params.C), params.K1, params.K2, params.c1, params.c2,
				    opts.increment, inst.exp_prod, inst.var_prod, inst.exp_dem, inst.var_dem, stocks.stocks, sp.choice);
				const auto sim = scirp::simulateProducerPolicy(inst.exp_prod, inst.var_prod, inst.exp_dem, inst.var_dem,
				  stocks.stocks, static_cast<int>(params.C), params.K1, params.K2, params.c1, params.c2, opts.increment,
				  sp.choice, vi, gen, std_unif, opts.sim_periods);
				const double total = sp.cost_transport + sp.cost_emergency + sp.cost_holding + sim.long_run_weekly_cost;
				std::cout << "[exact] inst=" << inst_id << " total=" << total << " sp=" << sp.obj_val
				          << " mdp_sim=" << sim.long_run_weekly_cost << '\n';
				if (opts.save_outputs)
				{
					scirp::appendRow("ExactCosts_" + tag + ".txt",
					  {static_cast<double>(inst_id), sp.cost_transport, sp.cost_emergency, sp.cost_holding,
					    sim.long_run_weekly_cost, sp.solve_time_ms, vi.solve_time_sec});
				}
			}
			else if (opts.method == "grid")
			{
				double best_total = std::numeric_limits<double>::infinity();
				for (double eta1 : exp_coef)
				{
					for (double eta2 : var_coef)
					{
						const auto sp = scirp::solveSetPartitioningHeuristic(env, pool, inst.exp_dem, inst.var_dem, eta1, eta2);
						const auto vi =
						  scirp::solveProducerValueIteration(static_cast<int>(params.C), params.K1, params.K2, params.c1, params.c2,
						    opts.increment, inst.exp_prod, inst.var_prod, inst.exp_dem, inst.var_dem, stocks.stocks, sp.choice);
						const auto sim = scirp::simulateProducerPolicy(inst.exp_prod, inst.var_prod, inst.exp_dem, inst.var_dem,
						  stocks.stocks, static_cast<int>(params.C), params.K1, params.K2, params.c1, params.c2, opts.increment,
						  sp.choice, vi, gen, std_unif, opts.sim_periods);
						const double total = sp.cost_transport + sp.cost_emergency + sp.cost_holding + sim.long_run_weekly_cost;
						if (total < best_total)
						{
							best_total = total;
						}
						if (opts.save_outputs)
						{
							scirp::appendRow("AllHCosts_" + tag + ".txt",
							  {static_cast<double>(inst_id), eta1, eta2, sp.cost_transport, sp.cost_emergency, sp.cost_holding,
							    sim.long_run_weekly_cost, sp.solve_time_ms, vi.solve_time_sec, sim.sim_time_sec,
							    static_cast<double>(scirp::isAllOnes(sp.choice.schedules))});
						}
					}
				}
				std::cout << "[grid] inst=" << inst_id << " best_total=" << best_total << '\n';
			}
			else
			{
				throw std::invalid_argument("Unknown method: " + opts.method);
			}
		}
		return EXIT_SUCCESS;
	}
	catch (const std::exception &e)
	{
		std::cerr << "Error: " << e.what() << '\n';
		return EXIT_FAILURE;
	}
}
