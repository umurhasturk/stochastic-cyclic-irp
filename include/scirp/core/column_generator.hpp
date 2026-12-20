// Base-stock precomputation, exact DP TSP route generation, and chance-constrained
// cluster-schedule column pool generation (zero global state).
#pragma once

#include "scirp/core/parameters.hpp"
#include "scirp/core/schedules.hpp"

#include <cstddef>
#include <utility>
#include <vector>

namespace scirp
{

struct StockPrecomp
{
	std::vector<std::vector<double>> stocks; // [days][customer]
	std::vector<int> max_days_stock;         // [customer]
};

struct RouteSubsets
{
	std::vector<std::vector<int>> beta_init;           // [subset][customer] in {0, 1}
	std::vector<double> route_len;                     // [subset] optimal TSP distance
	std::vector<std::vector<std::size_t>> route_nodes; // [subset] tour starting & ending at 0
};

struct ColumnPool
{
	std::vector<std::vector<int>> beta_j;
	std::vector<double> f_j;
	std::vector<double> transport;
	std::vector<double> emergency;
	std::vector<double> holding;
	std::vector<std::vector<int>> schedules;
	std::vector<std::vector<int>> periods_aft;
	std::vector<std::vector<int>> periods_bef;
	std::vector<double> route_len;
	std::vector<std::vector<double>> delta_j; // expected daily outflow [j][t]
	std::vector<std::vector<double>> var_j;   // daily outflow variance [j][t]
	std::vector<std::vector<std::size_t>> route_nodes;
};

StockPrecomp precomputeStocks(
  const std::vector<double> &exp_dem, const std::vector<double> &var_dem, double alpha, double u_bar);

std::pair<double, std::vector<std::size_t>> solveTspExact(
  const std::vector<std::vector<double>> &dist, const std::vector<int> &subset);

RouteSubsets precomputeFeasibleSubsets(std::size_t clus_lim, const std::vector<std::vector<double>> &dist,
  const std::vector<double> &exp_dem, const std::vector<double> &var_dem, double gamma_z, double truck_cap);

ColumnPool precomputeColumns(const RouteSubsets &subsets, const StockPrecomp &stock_info,
  const std::vector<double> &exp_dem, const std::vector<double> &var_dem, const ModelParams &params,
  const ScheduleCatalog &catalog, std::size_t week_days);

} // namespace scirp
