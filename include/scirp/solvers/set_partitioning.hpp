// Optional Gurobi-backed set-partitioning MIP models (exact and CFA-regularized).
#pragma once

#include "scirp/core/column_generator.hpp"
#include "scirp/solvers/producer_mdp.hpp"

#include "gurobi_c++.h"

#include <cstddef>
#include <vector>

namespace scirp
{

struct SetPartitioningSolution
{
	double obj_val = 0.0;
	double cost_transport = 0.0;
	double cost_emergency = 0.0;
	double cost_holding = 0.0;
	double create_time_ms = 0.0;
	double solve_time_ms = 0.0;
	CyclicScheduleChoice choice;
	std::vector<double> route_lens;
	std::vector<std::vector<std::size_t>> route_nodes;
};

SetPartitioningSolution solveSetPartitioningExact(GRBEnv &env, const ColumnPool &pool);

// Regularized set-partitioning formulation (setPartitioningModelHeuristicV2).
SetPartitioningSolution solveSetPartitioningHeuristic(GRBEnv &env, const ColumnPool &pool,
  const std::vector<double> &exp_dem, const std::vector<double> &var_dem, double eta1, double eta2);

} // namespace scirp
