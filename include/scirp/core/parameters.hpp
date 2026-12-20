// Economic, chance-constraint, and producer MDP parameters for the stochastic
// cyclic inventory routing problem (default values from sheet23/ins_param.txt).
#pragma once

#include <cstddef>

namespace scirp
{

struct ModelParams
{
	double W = 100.0;      // fixed cost per vehicle dispatch
	double w = 20.0;       // variable routing cost per unit distance
	double e = 10.0;       // emergency shipment unit penalty
	double Q = 1000.0;     // truck capacity
	double h = 0.05;       // customer unit holding cost per period
	double alpha = 0.95;   // stockout chance-constraint service level
	double gamma = 0.9;    // vehicle-capacity chance-constraint level
	double u_bar = 1000.0; // customer tank capacity
	double C = 300.0;      // base producer tank capacity per customer
	double K1 = 3000.0;    // fixed setup cost for external hydrogen purchase
	double K2 = 15000.0;   // fixed penalty for producer shortage (emergency)
	double c1 = 25.0;      // unit external purchase cost
	double c2 = 2.0;       // unit surplus sale revenue
	double discount = 0.9999;

	static ModelParams paperDefault()
	{
		return ModelParams{};
	}

	// Scales capacity and holding cost for a given (n_cust, week_days) setting.
	ModelParams scaledFor(std::size_t n_cust, std::size_t week_days) const
	{
		ModelParams out = *this;
		constexpr double kBaseWeekDays = 7.0;
		const double ratio = kBaseWeekDays / static_cast<double>(week_days);
		out.C *= static_cast<double>(n_cust);
		out.h *= ratio;
		return out;
	}
};

} // namespace scirp
