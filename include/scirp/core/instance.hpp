// Synthetic instance representation and generator (locations, distances,
// stochastic customer demands, and stochastic green-hydrogen production).
#pragma once

#include <cstddef>
#include <random>
#include <vector>

namespace scirp
{

struct Instance
{
	std::vector<std::vector<double>> dist; // [n_cust + 1][n_cust + 1], index 0 = producer
	std::vector<double> exp_dem;           // [n_cust]
	std::vector<double> var_dem;           // [n_cust]
	double exp_prod = 0.0;
	double var_prod = 0.0;
};

std::vector<std::vector<double>> computeDistanceMatrix(
  const std::vector<double> &loc_x, const std::vector<double> &loc_y);

// Generates a reproducible instance scaled by week_day_ratio = 7.0 / week_days.
Instance generateInstance(
  std::size_t n_cust, std::size_t week_days, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif);

} // namespace scirp
