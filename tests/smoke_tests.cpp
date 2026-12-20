// Pure C++20 smoke tests for stochastic-cyclic-irp core and producer MDP.
#include "scirp/core/column_generator.hpp"
#include "scirp/core/instance.hpp"
#include "scirp/core/normal_math.hpp"
#include "scirp/core/parameters.hpp"
#include "scirp/core/schedules.hpp"
#include "scirp/solvers/producer_mdp.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

namespace
{

int g_failures = 0;

void expect(bool cond, const std::string &msg)
{
	if (!cond)
	{
		std::cerr << "FAIL: " << msg << '\n';
		++g_failures;
	}
}

void expectNear(double a, double b, double tol, const std::string &msg)
{
	if (std::abs(a - b) > tol)
	{
		std::cerr << "FAIL: " << msg << " (got " << a << ", expected " << b << ")\n";
		++g_failures;
	}
}

void testNormalMath()
{
	expectNear(scirp::normalQuantile(0.5), 0.0, 1e-12, "quantile(0.5) == 0");
	expectNear(scirp::normalQuantile(0.95), 1.6448536269514722, 1e-8, "quantile(0.95)");
	expectNear(scirp::normalQuantile(0.975), 1.959963984540054, 1e-8, "quantile(0.975)");

	for (double p : {0.001, 0.05, 0.5, 0.9, 0.95, 0.999})
	{
		expectNear(scirp::normalCdf(scirp::normalQuantile(p)), p, 1e-8, "CDF(quantile(p)) round-trip");
	}

	for (double mu : {-50.0, 0.0, 25.0})
	{
		const double sigma = 12.0;
		const double e_pos = scirp::expectedPositivePartNormal(mu, sigma);
		const double e_neg = scirp::expectedNegativePartNormal(mu, sigma);
		expectNear(e_pos - e_neg, mu, 1e-9, "E[X+] - E[X-] == mu");
	}

	expectNear(scirp::expectedPositivePartNormal(5.0, 0.0), 5.0, 1e-12, "E[X+] sigma=0 positive");
	expectNear(scirp::expectedPositivePartNormal(-5.0, 0.0), 0.0, 1e-12, "E[X+] sigma=0 negative");
	expectNear(scirp::expectedNegativePartNormal(-5.0, 0.0), 5.0, 1e-12, "E[X-] sigma=0 negative");
	expectNear(scirp::expectedNegativePartNormal(5.0, 0.0), 0.0, 1e-12, "E[X-] sigma=0 positive");
}

void testInstanceAndReproducibility()
{
	auto gen_inst = [](std::size_t seed)
	{
		std::mt19937 gen(static_cast<std::mt19937::result_type>(seed));
		std::uniform_real_distribution<> unif(0.0, 1.0);
		return scirp::generateInstance(4, 5, gen, unif);
	};

	const auto i1 = gen_inst(123);
	const auto i2 = gen_inst(123);
	expect(i1.dist.size() == 5, "dist size == n_cust + 1");
	expectNear(i1.exp_prod, i2.exp_prod, 1e-12, "same seed reproduces exp_prod");
	expect(i1.exp_prod > 0.0 && i1.var_prod > 0.0, "positive supply stats");

	for (std::size_t i = 0; i < 5; ++i)
	{
		expectNear(i1.dist[i][i], 0.0, 1e-12, "dist diag zero");
		for (std::size_t j = 0; j < 5; ++j)
		{
			expectNear(i1.dist[i][j], i1.dist[j][i], 1e-12, "dist symmetric");
		}
	}
	for (std::size_t c = 0; c < 4; ++c)
	{
		expect(i1.exp_dem[c] > 0.0 && i1.var_dem[c] > 0.0, "positive demand stats");
	}
}

void testSchedules()
{
	const auto cat = scirp::generateSchedules(5);
	expect(cat.schedules.size() == 31, "2^5 - 1 == 31 schedules");
	for (std::size_t i = 0; i < cat.schedules.size(); ++i)
	{
		const int sum_bef = std::accumulate(cat.freq_bef[i].begin(), cat.freq_bef[i].end(), 0);
		const int sum_aft = std::accumulate(cat.freq_aft[i].begin(), cat.freq_aft[i].end(), 0);
		expect(sum_bef == 5, "wrap-around periods before sum to week_days");
		expect(sum_aft == 5, "wrap-around periods after sum to week_days");
	}
	expect(scirp::isAllOnes(cat.schedules.back()), "last schedule is all ones");
}

void testColumnGenerationAndProducerMdp()
{
	constexpr std::size_t kCust = 4;
	constexpr std::size_t kDays = 5;
	constexpr int kInc = 20;

	std::mt19937 gen(1);
	std::uniform_real_distribution<> unif(0.0, 1.0);
	const auto inst = scirp::generateInstance(kCust, kDays, gen, unif);
	const auto params = scirp::ModelParams::paperDefault().scaledFor(kCust, kDays);
	const double gamma_z = scirp::normalQuantile(params.gamma);

	const auto catalog = scirp::generateSchedules(kDays);
	const auto stocks = scirp::precomputeStocks(inst.exp_dem, inst.var_dem, params.alpha, params.u_bar);
	const auto subsets =
	  scirp::precomputeFeasibleSubsets(kCust, inst.dist, inst.exp_dem, inst.var_dem, gamma_z, params.Q);
	const auto pool = scirp::precomputeColumns(subsets, stocks, inst.exp_dem, inst.var_dem, params, catalog, kDays);

	expect(!subsets.route_len.empty(), "feasible route subsets non-empty");
	expect(!pool.f_j.empty(), "column pool non-empty");
	for (double cost : pool.f_j)
	{
		expect(cost > 0.0 && std::isfinite(cost), "column cost finite and positive");
	}

	scirp::CyclicScheduleChoice choice;
	choice.schedules.assign(kCust, std::vector<int>(kDays, 1));
	choice.periods_aft.assign(kCust, std::vector<int>(kDays, 1));
	choice.periods_bef.assign(kCust, std::vector<int>(kDays, 1));
	choice.clusters.assign(kCust, std::vector<int>(kCust, 0));
	for (std::size_t c = 0; c < kCust; ++c)
	{
		choice.clusters[c][c] = 1;
	}

	const auto vi = scirp::solveProducerValueIteration(static_cast<int>(params.C), params.K1, params.K2, params.c1,
	  params.c2, kInc, inst.exp_prod, inst.var_prod, inst.exp_dem, inst.var_dem, stocks.stocks, choice);
	expect(std::isfinite(vi.approx_weekly_cost) && vi.approx_weekly_cost > 0.0, "VI weekly cost finite and positive");

	const auto sim =
	  scirp::simulateProducerPolicy(inst.exp_prod, inst.var_prod, inst.exp_dem, inst.var_dem, stocks.stocks,
	    static_cast<int>(params.C), params.K1, params.K2, params.c1, params.c2, kInc, choice, vi, gen, unif, 50'000);
	expect(std::isfinite(sim.long_run_weekly_cost), "simulated cost finite");
	expect(sim.p_buy >= 0.0 && sim.p_buy <= 1.0, "p_buy in [0, 1]");
	expect(sim.p_emergency >= 0.0 && sim.p_emergency <= 1.0, "p_emergency in [0, 1]");

	std::cout << "VI approx weekly cost: " << vi.approx_weekly_cost
	          << ", simulated weekly cost: " << sim.long_run_weekly_cost << '\n';
}

} // namespace

int main()
{
	testNormalMath();
	testInstanceAndReproducibility();
	testSchedules();
	testColumnGenerationAndProducerMdp();

	if (g_failures == 0)
	{
		std::cout << "All SCIRP smoke tests passed.\n";
		return EXIT_SUCCESS;
	}
	std::cerr << g_failures << " test(s) failed.\n";
	return EXIT_FAILURE;
}
