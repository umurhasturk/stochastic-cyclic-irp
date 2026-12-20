#include "scirp/solvers/set_partitioning.hpp"

#include <chrono>
#include <numeric>
#include <string>

namespace scirp
{

namespace
{

SetPartitioningSolution solveSetPartitioningImpl(GRBEnv &env, const ColumnPool &pool,
  const std::vector<double> *exp_dem, const std::vector<double> *var_dem, double eta1, double eta2)
{
	const auto t_create_start = std::chrono::high_resolution_clock::now();

	GRBModel model(env);
	model.set(GRB_IntParam_OutputFlag, 0);

	const std::size_t size_j = pool.f_j.size();
	const std::size_t n_cust = pool.beta_j[0].size();
	const std::size_t week_days = pool.schedules[0].size();

	std::vector<GRBVar> z(size_j);
	for (std::size_t j = 0; j < size_j; ++j)
	{
		z[j] = model.addVar(0.0, 1.0, pool.f_j[j], GRB_BINARY, "z_" + std::to_string(j));
	}

	for (std::size_t i = 0; i < n_cust; ++i)
	{
		GRBLinExpr cover = 0;
		for (std::size_t j = 0; j < size_j; ++j)
		{
			if (pool.beta_j[j][i] != 0)
			{
				cover += z[j];
			}
		}
		model.addConstr(cover == 1);
	}

	if (exp_dem != nullptr && var_dem != nullptr)
	{
		const double exp_prod = std::accumulate(exp_dem->begin(), exp_dem->end(), 0.0);
		const double var_daily = std::accumulate(var_dem->begin(), var_dem->end(), 0.0);
		const double wd = static_cast<double>(week_days);

		for (std::size_t t = 0; t < week_days; ++t)
		{
			GRBLinExpr exp_flow = 0;
			GRBLinExpr var_flow = 0;
			for (std::size_t j = 0; j < size_j; ++j)
			{
				exp_flow += pool.delta_j[j][t] * z[j];
				var_flow += pool.var_j[j][t] * z[j];
			}
			GRBVar m1 = model.addVar(0.0, GRB_INFINITY, eta1 / wd, GRB_CONTINUOUS, "M1_" + std::to_string(t));
			GRBVar m2 = model.addVar(0.0, GRB_INFINITY, eta2 / wd, GRB_CONTINUOUS, "M2_" + std::to_string(t));
			model.addConstr(exp_flow <= exp_prod + m1);
			model.addConstr(exp_flow >= exp_prod - m1);
			model.addConstr(var_flow <= var_daily + m2);
			model.addConstr(var_flow >= var_daily - m2);
		}
	}

	const auto t_create_end = std::chrono::high_resolution_clock::now();
	model.optimize();
	const auto t_solve_end = std::chrono::high_resolution_clock::now();

	SetPartitioningSolution sol;
	sol.create_time_ms = std::chrono::duration<double, std::milli>(t_create_end - t_create_start).count();
	sol.solve_time_ms = std::chrono::duration<double, std::milli>(t_solve_end - t_create_end).count();
	sol.obj_val = model.get(GRB_DoubleAttr_ObjVal);

	for (std::size_t j = 0; j < size_j; ++j)
	{
		if (z[j].get(GRB_DoubleAttr_X) > 0.99)
		{
			sol.cost_transport += pool.transport[j];
			sol.cost_emergency += pool.emergency[j];
			sol.cost_holding += pool.holding[j];
			sol.choice.schedules.push_back(pool.schedules[j]);
			sol.choice.clusters.push_back(pool.beta_j[j]);
			sol.choice.periods_aft.push_back(pool.periods_aft[j]);
			sol.choice.periods_bef.push_back(pool.periods_bef[j]);
			sol.route_lens.push_back(pool.route_len[j]);
			sol.route_nodes.push_back(pool.route_nodes[j]);
		}
	}

	return sol;
}

} // namespace

SetPartitioningSolution solveSetPartitioningExact(GRBEnv &env, const ColumnPool &pool)
{
	return solveSetPartitioningImpl(env, pool, nullptr, nullptr, 0.0, 0.0);
}

SetPartitioningSolution solveSetPartitioningHeuristic(GRBEnv &env, const ColumnPool &pool,
  const std::vector<double> &exp_dem, const std::vector<double> &var_dem, double eta1, double eta2)
{
	return solveSetPartitioningImpl(env, pool, &exp_dem, &var_dem, eta1, eta2);
}

} // namespace scirp
