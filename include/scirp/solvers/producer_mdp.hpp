// Pure C++20 producer-inventory MDP solver (average-cost value iteration,
// valueIterationV2undV1) and long-run Monte Carlo policy simulator.
#pragma once

#include <cstddef>
#include <random>
#include <vector>

namespace scirp
{

struct DiscreteProb
{
	double value = 0.0;
	double prob = 0.0;
};

struct CyclicScheduleChoice
{
	std::vector<std::vector<int>> schedules;   // [cluster][t] in {0, 1}
	std::vector<std::vector<int>> clusters;    // [cluster][customer] in {0, 1}
	std::vector<std::vector<int>> periods_aft; // [cluster][t]
	std::vector<std::vector<int>> periods_bef; // [cluster][t]
};

struct ProducerVIResult
{
	double approx_weekly_cost = 0.0;
	std::vector<std::vector<double>> values; // [t][s2]
	std::vector<std::vector<int>> policies;  // [t][s2] in grid-step units (buy>0, sell<0)
	int space_lb = 0;
	int space_ub = 0;
	double solve_time_sec = 0.0;
	std::size_t iterations = 0;
};

struct ProducerSimResult
{
	double long_run_weekly_cost = 0.0;
	double p_buy = 0.0;
	double p_emergency = 0.0;
	double avg_buy = 0.0;
	double avg_sell = 0.0;
	double sim_time_sec = 0.0;
};

// Discretizes N(mean, var) over [0, round(2*mean/inc)*inc] (findProbForNormalV0).
std::vector<DiscreteProb> discretizeNormal(double mean, double var, int increment);

// Discretizes N(mean, var) clipped to [max(mean-3sd, lb), min(mean+3sd, ub)] (V1).
std::vector<DiscreteProb> discretizeNormalClipped(double mean, double var, int increment, int space_lb, int space_ub);

ProducerVIResult solveProducerValueIteration(int tank_cap, double K1, double K2, double c1, double c2, int increment,
  double exp_prod, double var_prod, const std::vector<double> &exp_dem, const std::vector<double> &var_dem,
  const std::vector<std::vector<double>> &stocks, const CyclicScheduleChoice &choice, double theta = 0.1,
  std::size_t max_iterations = 50000);

ProducerSimResult simulateProducerPolicy(double exp_prod, double var_prod, const std::vector<double> &exp_dem,
  const std::vector<double> &var_dem, const std::vector<std::vector<double>> &stocks, int tank_cap, double K1,
  double K2, double c1, double c2, int increment, const CyclicScheduleChoice &choice, const ProducerVIResult &vi_result,
  std::mt19937 &gen, std::uniform_real_distribution<> &std_unif, std::size_t n_periods = 25'000'000);

} // namespace scirp
