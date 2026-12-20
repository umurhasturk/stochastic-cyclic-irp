#include "scirp/core/instance.hpp"

#include <cmath>
#include <numeric>

namespace scirp
{

std::vector<std::vector<double>> computeDistanceMatrix(
  const std::vector<double> &loc_x, const std::vector<double> &loc_y)
{
	const std::size_t n = loc_x.size();
	std::vector<std::vector<double>> dist(n, std::vector<double>(n, 0.0));
	for (std::size_t i = 0; i < n; ++i)
	{
		for (std::size_t j = 0; j < n; ++j)
		{
			const double dx = loc_x[i] - loc_x[j];
			const double dy = loc_y[i] - loc_y[j];
			dist[i][j] = std::sqrt(dx * dx + dy * dy);
		}
	}
	return dist;
}

Instance generateInstance(
  std::size_t n_cust, std::size_t week_days, std::mt19937 &gen, std::uniform_real_distribution<> &std_unif)
{
	constexpr double kDemandLb = 100.0;
	constexpr double kDemandUb = 400.0;
	constexpr double kDemandCvLb = 0.1;
	constexpr double kDemandCvUb = 0.2;
	constexpr double kSupplyDemandRatio = 1.0;
	constexpr double kSupplyCv = 0.15;
	constexpr double kSquareDim = 10.0;
	constexpr double kBaseWeekDays = 7.0;

	std::vector<double> loc_x;
	std::vector<double> loc_y;
	loc_x.reserve(n_cust + 1);
	loc_y.reserve(n_cust + 1);
	loc_x.push_back(std_unif(gen) * kSquareDim);
	loc_y.push_back(std_unif(gen) * kSquareDim);

	Instance inst;
	inst.exp_dem.reserve(n_cust);
	inst.var_dem.reserve(n_cust);

	for (std::size_t c = 0; c < n_cust; ++c)
	{
		loc_x.push_back(std_unif(gen) * kSquareDim);
		loc_y.push_back(std_unif(gen) * kSquareDim);

		const double mean = std_unif(gen) * (kDemandUb - kDemandLb) + kDemandLb;
		const double sd = mean * (std_unif(gen) * (kDemandCvUb - kDemandCvLb) + kDemandCvLb);
		inst.exp_dem.push_back(mean);
		inst.var_dem.push_back(sd * sd);
	}

	inst.exp_prod = kSupplyDemandRatio * std::accumulate(inst.exp_dem.begin(), inst.exp_dem.end(), 0.0);
	// Preserve RNG consumption order from legacy instanceRandomizer.cpp.
	(void)std_unif(gen);
	const double prod_sd = inst.exp_prod * kSupplyCv;
	inst.var_prod = prod_sd * prod_sd;

	const double week_day_ratio = kBaseWeekDays / static_cast<double>(week_days);
	for (std::size_t c = 0; c < n_cust; ++c)
	{
		inst.exp_dem[c] *= week_day_ratio;
		inst.var_dem[c] *= week_day_ratio;
	}
	inst.exp_prod *= week_day_ratio;
	inst.var_prod *= week_day_ratio;

	inst.dist = computeDistanceMatrix(loc_x, loc_y);
	return inst;
}

} // namespace scirp
