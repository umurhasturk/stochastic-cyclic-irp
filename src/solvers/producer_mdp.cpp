#include "scirp/solvers/producer_mdp.hpp"

#include "scirp/core/normal_math.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace scirp
{

namespace
{

std::vector<DiscreteProb> discretizeRange(double mean, double var, int increment, int lb_grid, int ub_grid)
{
	if (ub_grid < lb_grid)
	{
		ub_grid = lb_grid;
	}
	const double sd = std::sqrt(std::max(var, 0.0));
	const double half_inc = static_cast<double>(increment) * 0.5;
	const auto dim = static_cast<std::size_t>(ub_grid - lb_grid + 1);
	std::vector<DiscreteProb> out(dim);

	double prev_cdf = 0.0;
	for (std::size_t idx = 0; idx + 1 < dim; ++idx)
	{
		const double val = static_cast<double>(lb_grid + static_cast<int>(idx)) * static_cast<double>(increment);
		const double curr_cdf =
		  (sd > 0.0) ? normalCdf((val + half_inc - mean) / sd) : ((val + half_inc >= mean) ? 1.0 : 0.0);
		out[idx] = {val, std::max(0.0, curr_cdf - prev_cdf)};
		prev_cdf = curr_cdf;
	}
	const double last_val = static_cast<double>(ub_grid) * static_cast<double>(increment);
	out.back() = {last_val, std::max(0.0, 1.0 - prev_cdf)};
	return out;
}

std::pair<int, int> computeStateBounds(int tank_cap, int increment, double exp_prod, double var_prod,
  const std::vector<double> &exp_dem, const std::vector<double> &var_dem)
{
	const auto prod_prob = discretizeNormal(exp_prod, var_prod, increment);
	const double min_prod = prod_prob.front().value;
	const double max_prod = prod_prob.back().value;

	double min_dem = 0.0;
	double max_dem = 0.0;
	for (std::size_t i = 0; i < exp_dem.size(); ++i)
	{
		const auto dem_prob = discretizeNormal(exp_dem[i], var_dem[i], increment);
		min_dem += dem_prob.front().value;
		max_dem += dem_prob.back().value;
	}

	const int lb = static_cast<int>(std::llround((min_prod - max_dem) / increment)) * increment;
	const int ub =
	  static_cast<int>(std::llround((static_cast<double>(tank_cap) + max_prod - min_dem) / increment)) * increment;
	return {lb, ub};
}

std::vector<std::vector<DiscreteProb>> buildNetOutflowProbs(double exp_prod, double var_prod,
  const std::vector<double> &exp_dem, const std::vector<double> &var_dem,
  const std::vector<std::vector<double>> &stocks, const CyclicScheduleChoice &choice, int increment, int space_lb,
  int space_ub, int tank_cap)
{
	const std::size_t n_cust = exp_dem.size();
	const std::size_t n_clus = choice.schedules.size();
	const std::size_t week_days = choice.schedules[0].size();
	const int flow_ub = space_ub - tank_cap;

	std::vector<std::vector<DiscreteProb>> net_probs(week_days);
	for (std::size_t t = 0; t < week_days; ++t)
	{
		double mean_net = exp_prod;
		double var_net = var_prod;
		for (std::size_t k = 0; k < n_clus; ++k)
		{
			if (choice.schedules[k][t] == 0)
			{
				continue;
			}
			const auto p_aft = static_cast<std::size_t>(choice.periods_aft[k][t]);
			const auto p_bef = static_cast<std::size_t>(choice.periods_bef[k][t]);
			for (std::size_t i = 0; i < n_cust; ++i)
			{
				if (choice.clusters[k][i] != 0)
				{
					mean_net += -stocks[p_aft][i] + stocks[p_bef][i] - static_cast<double>(p_bef) * exp_dem[i];
					var_net += static_cast<double>(p_bef) * var_dem[i];
				}
			}
		}
		net_probs[t] = discretizeNormalClipped(mean_net, var_net, increment, space_lb, flow_ub);
	}
	return net_probs;
}

} // namespace

std::vector<DiscreteProb> discretizeNormal(double mean, double var, int increment)
{
	const int ub_grid = std::max(0, static_cast<int>(std::llround((2.0 * mean) / static_cast<double>(increment))));
	return discretizeRange(mean, var, increment, 0, ub_grid);
}

std::vector<DiscreteProb> discretizeNormalClipped(double mean, double var, int increment, int space_lb, int space_ub)
{
	const double sd = std::sqrt(std::max(var, 0.0));
	const double inc_d = static_cast<double>(increment);
	const int lb_grid = std::max(static_cast<int>(std::llround((mean - 3.0 * sd) / inc_d)), space_lb / increment);
	const int ub_grid = std::min(static_cast<int>(std::llround((mean + 3.0 * sd) / inc_d)), space_ub / increment);
	return discretizeRange(mean, var, increment, lb_grid, ub_grid);
}

ProducerVIResult solveProducerValueIteration(int tank_cap, double K1, double K2, double c1, double c2, int increment,
  double exp_prod, double var_prod, const std::vector<double> &exp_dem, const std::vector<double> &var_dem,
  const std::vector<std::vector<double>> &stocks, const CyclicScheduleChoice &choice, double theta,
  std::size_t max_iterations)
{
	if (choice.schedules.empty() || increment <= 0)
	{
		throw std::invalid_argument("solveProducerValueIteration: invalid schedule or increment.");
	}

	const auto t_start = std::chrono::high_resolution_clock::now();
	const std::size_t week_days = choice.schedules[0].size();
	const auto [space_lb, space_ub] = computeStateBounds(tank_cap, increment, exp_prod, var_prod, exp_dem, var_dem);
	const auto net_probs =
	  buildNetOutflowProbs(exp_prod, var_prod, exp_dem, var_dem, stocks, choice, increment, space_lb, space_ub, tank_cap);

	const int lb_int = space_lb / increment;
	const int ub_int = space_ub / increment;
	const int cap_int = tank_cap / increment;

	const auto size1 = static_cast<std::size_t>(cap_int + 1);
	const auto size2 = static_cast<std::size_t>(ub_int - lb_int + 1);

	std::vector<std::vector<double>> v1(week_days, std::vector<double>(size1, 0.0));
	std::vector<std::vector<double>> v2(week_days, std::vector<double>(size2, 0.0));
	std::vector<std::vector<double>> v1_change(week_days, std::vector<double>(size1, 0.0));
	std::vector<std::vector<int>> policies(week_days, std::vector<int>(size2, 0));

	std::vector<int> net_start_int(week_days, 0);
	for (std::size_t t = 0; t < week_days; ++t)
	{
		net_start_int[t] = static_cast<int>(std::llround(net_probs[t].front().value)) / increment;
	}

	// Precompute linear purchase/sale costs for every feasible step q1q2 in [-ub_int, cap_int - lb_int].
	const int cost_min_q = -ub_int;
	const int cost_max_q = cap_int - lb_int;
	std::vector<double> action_cost(static_cast<std::size_t>(cost_max_q - cost_min_q + 1), 0.0);
	for (int q = cost_min_q; q <= cost_max_q; ++q)
	{
		const double q1 = static_cast<double>(std::max(q, 0) * increment);
		const double q2 = static_cast<double>(std::max(-q, 0) * increment);
		action_cost[static_cast<std::size_t>(q - cost_min_q)] = c1 * q1 - c2 * q2;
	}

	double prev_span = std::numeric_limits<double>::infinity();
	double stop_cond = std::numeric_limits<double>::infinity();
	std::size_t iters = 0;

	while (stop_cond >= theta && iters < max_iterations)
	{
		++iters;
		double max_change = 0.0;
		double min_change = std::numeric_limits<double>::infinity();

		for (std::size_t t = 0; t < week_days; ++t)
		{
			const auto &probs_t = net_probs[t];
			for (std::size_t s1 = 0; s1 < size1; ++s1)
			{
				double expected = 0.0;
				int s2_idx = static_cast<int>(s1) + net_start_int[t] - lb_int;
				for (std::size_t u = 0; u < probs_t.size(); ++u, ++s2_idx)
				{
					const int clamped = std::clamp(s2_idx, 0, static_cast<int>(size2) - 1);
					expected += probs_t[u].prob * v2[t][static_cast<std::size_t>(clamped)];
				}
				const double curr_change = std::abs(v1[t][s1] - expected);
				const double diff = std::abs(v1_change[t][s1] - curr_change);
				v1[t][s1] = expected;
				min_change = std::min(min_change, diff);
				max_change = std::max(max_change, diff);
				v1_change[t][s1] = curr_change;
			}
		}

		for (std::size_t t = 0; t < week_days; ++t)
		{
			const std::size_t tt = (t + 1) % week_days;
			for (std::size_t s2 = 0; s2 < size2; ++s2)
			{
				const int inv_int = lb_int + static_cast<int>(s2);
				const double k2_cost = (inv_int < 0) ? K2 : 0.0;
				double best_val = std::numeric_limits<double>::infinity();
				int best_policy = 0;

				for (std::size_t s1 = 0; s1 < size1; ++s1)
				{
					const int q = static_cast<int>(s1) - inv_int;
					const double k1_cost = (q > 0) ? K1 : 0.0;
					const double val = k1_cost + k2_cost + action_cost[static_cast<std::size_t>(q - cost_min_q)] + v1[tt][s1];
					if (val < best_val)
					{
						best_val = val;
						best_policy = q;
					}
				}
				v2[t][s2] = best_val;
				policies[t][s2] = best_policy;
			}
		}

		const double span = max_change - min_change;
		stop_cond = std::abs(prev_span - span);
		prev_span = span;
	}

	const std::size_t mid_idx = (size1 - 1) / 2;
	double approx_weekly = 0.0;
	for (std::size_t t = 0; t < week_days; ++t)
	{
		approx_weekly += v1_change[t][mid_idx];
	}

	const double elapsed = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t_start).count();

	return {approx_weekly, std::move(v2), std::move(policies), space_lb, space_ub, elapsed, iters};
}

ProducerSimResult simulateProducerPolicy(double exp_prod, double var_prod, const std::vector<double> &exp_dem,
  const std::vector<double> &var_dem, const std::vector<std::vector<double>> &stocks, int tank_cap, double K1,
  double K2, double c1, double c2, int increment, const CyclicScheduleChoice &choice, const ProducerVIResult &vi_result,
  std::mt19937 &gen, std::uniform_real_distribution<> &std_unif, std::size_t n_periods)
{
	const auto t_start = std::chrono::high_resolution_clock::now();
	const std::size_t week_days = choice.schedules[0].size();
	const auto net_probs = buildNetOutflowProbs(
	  exp_prod, var_prod, exp_dem, var_dem, stocks, choice, increment, vi_result.space_lb, vi_result.space_ub, tank_cap);

	const std::size_t warm_up = std::min(week_days * 300, n_periods / 4);
	const auto max_s = static_cast<int>(vi_result.policies[0].size()) - 1;

	double prod_inv = 0.0;
	double sum_delta1 = 0.0;
	double sum_delta2 = 0.0;
	double sum_buy = 0.0;
	double sum_sell = 0.0;

	for (std::size_t t = 0; t < n_periods; ++t)
	{
		const std::size_t day = t % week_days;
		const auto &probs_day = net_probs[day];
		const double u = std_unif(gen);
		double cumul = 0.0;
		double net_flow = probs_day.back().value;
		for (const auto &dp : probs_day)
		{
			cumul += dp.prob;
			if (cumul > u)
			{
				net_flow = dp.value;
				break;
			}
		}

		prod_inv += net_flow;
		const int s_raw = static_cast<int>(std::llround((prod_inv - static_cast<double>(vi_result.space_lb)) / increment));
		const auto s_idx = static_cast<std::size_t>(std::clamp(s_raw, 0, max_s));

		const int action = vi_result.policies[day][s_idx];
		const double buy = static_cast<double>(std::max(action, 0) * increment);
		const double sell = static_cast<double>(std::max(-action, 0) * increment);

		if (t >= warm_up)
		{
			if (buy > 0.001)
			{
				sum_delta1 += 1.0;
			}
			if (prod_inv < -0.001)
			{
				sum_delta2 += 1.0;
			}
			sum_buy += buy;
			sum_sell += sell;
		}
		prod_inv += buy - sell;
	}

	const double denom = static_cast<double>(n_periods - warm_up);
	const double p_buy = sum_delta1 / denom;
	const double p_emerg = sum_delta2 / denom;
	const double avg_buy = sum_buy / denom;
	const double avg_sell = sum_sell / denom;
	const double weekly_cost =
	  (K1 * p_buy + K2 * p_emerg + c1 * avg_buy - c2 * avg_sell) * static_cast<double>(week_days);

	const double elapsed = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t_start).count();

	return {weekly_cost, p_buy, p_emerg, avg_buy, avg_sell, elapsed};
}

} // namespace scirp
