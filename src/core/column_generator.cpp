#include "scirp/core/column_generator.hpp"

#include "scirp/core/normal_math.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace scirp
{

namespace
{

std::pair<double, std::vector<std::size_t>> tspDpInner(std::size_t curr_node, const std::vector<int> &remaining,
  const std::vector<std::vector<double>> &dist, std::vector<std::size_t> tour)
{
	const int left = std::accumulate(remaining.begin(), remaining.end(), 0);
	if (left == 1)
	{
		for (std::size_t i = 0; i < remaining.size(); ++i)
		{
			if (remaining[i] != 0)
			{
				const double cost = dist[curr_node][i + 1] + dist[i + 1][0];
				tour.push_back(i + 1);
				tour.push_back(0);
				return {cost, std::move(tour)};
			}
		}
	}

	double best_cost = std::numeric_limits<double>::infinity();
	std::vector<std::size_t> best_tour;

	for (std::size_t i = 0; i < remaining.size(); ++i)
	{
		if (remaining[i] == 0)
		{
			continue;
		}
		std::vector<int> next_rem = remaining;
		next_rem[i] = 0;
		std::vector<std::size_t> next_tour = tour;
		next_tour.push_back(i + 1);

		auto [sub_cost, cand_tour] = tspDpInner(i + 1, next_rem, dist, std::move(next_tour));
		const double total = dist[curr_node][i + 1] + sub_cost;
		if (total < best_cost)
		{
			best_cost = total;
			best_tour = std::move(cand_tour);
		}
	}

	return {best_cost, std::move(best_tour)};
}

void enumerateSubsetsRec(std::vector<int> &subset, std::size_t n_cust, double truck_cap,
  const std::vector<std::vector<double>> &dist, const std::vector<double> &exp_dem, const std::vector<double> &var_dem,
  std::size_t clus_lim, double gamma_z, std::size_t idx, std::size_t clus_size, double curr_exp, double curr_var,
  RouteSubsets &out)
{
	// Chance-constraint pruning (Section 4.1): mean + z_gamma * sd <= Q.
	const double inv_quantile = curr_exp + gamma_z * std::sqrt(curr_var);
	if (inv_quantile > truck_cap || clus_size > clus_lim)
	{
		return;
	}

	if (idx == n_cust)
	{
		if (clus_size > 0)
		{
			auto [cost, tour] = solveTspExact(dist, subset);
			out.beta_init.push_back(subset);
			out.route_len.push_back(cost);
			out.route_nodes.push_back(std::move(tour));
		}
		return;
	}

	enumerateSubsetsRec(
	  subset, n_cust, truck_cap, dist, exp_dem, var_dem, clus_lim, gamma_z, idx + 1, clus_size, curr_exp, curr_var, out);

	subset[idx] = 1;
	enumerateSubsetsRec(subset, n_cust, truck_cap, dist, exp_dem, var_dem, clus_lim, gamma_z, idx + 1, clus_size + 1,
	  curr_exp + exp_dem[idx], curr_var + var_dem[idx], out);
	subset[idx] = 0;
}

int maxDaysTruckChanceConstraint(const std::vector<int> &subset, const std::vector<double> &exp_dem,
  const std::vector<double> &var_dem, double gamma, double truck_cap)
{
	double gr_exp = 0.0;
	double gr_var = 0.0;
	for (std::size_t i = 0; i < subset.size(); ++i)
	{
		if (subset[i] != 0)
		{
			gr_exp += exp_dem[i];
			gr_var += var_dem[i];
		}
	}
	int curr_t = 0;
	while (true)
	{
		++curr_t;
		const double t_d = static_cast<double>(curr_t);
		if (normalQuantile(gamma, t_d * gr_exp, std::sqrt(t_d * gr_var)) > truck_cap)
		{
			return curr_t - 1;
		}
	}
}

} // namespace

StockPrecomp precomputeStocks(
  const std::vector<double> &exp_dem, const std::vector<double> &var_dem, double alpha, double u_bar)
{
	const std::size_t n_cust = exp_dem.size();
	StockPrecomp out;
	out.stocks.emplace_back(n_cust, 0.0);
	out.max_days_stock.assign(n_cust, 0);

	std::size_t curr_max_t = 0;
	for (std::size_t i = 0; i < n_cust; ++i)
	{
		std::size_t curr_t = 0;
		while (true)
		{
			++curr_t;
			const double t_d = static_cast<double>(curr_t);
			const double stock = normalQuantile(alpha, t_d * exp_dem[i], std::sqrt(t_d * var_dem[i]));
			if (stock > u_bar)
			{
				out.max_days_stock[i] = static_cast<int>(curr_t - 1);
				break;
			}
			if (curr_t > curr_max_t)
			{
				out.stocks.emplace_back(n_cust, 0.0);
				++curr_max_t;
			}
			out.stocks[curr_t][i] = stock;
		}
	}
	return out;
}

std::pair<double, std::vector<std::size_t>> solveTspExact(
  const std::vector<std::vector<double>> &dist, const std::vector<int> &subset)
{
	return tspDpInner(0, subset, dist, {0});
}

RouteSubsets precomputeFeasibleSubsets(std::size_t clus_lim, const std::vector<std::vector<double>> &dist,
  const std::vector<double> &exp_dem, const std::vector<double> &var_dem, double gamma_z, double truck_cap)
{
	const std::size_t n_cust = dist[0].size() - 1;
	std::vector<int> subset(n_cust, 0);
	RouteSubsets out;
	enumerateSubsetsRec(subset, n_cust, truck_cap, dist, exp_dem, var_dem, clus_lim, gamma_z, 0, 0, 0.0, 0.0, out);
	return out;
}

ColumnPool precomputeColumns(const RouteSubsets &subsets, const StockPrecomp &stock_info,
  const std::vector<double> &exp_dem, const std::vector<double> &var_dem, const ModelParams &params,
  const ScheduleCatalog &catalog, std::size_t week_days)
{
	const std::size_t n_cust = exp_dem.size();
	ColumnPool pool;

	for (std::size_t subs = 0; subs < subsets.route_len.size(); ++subs)
	{
		const auto &subset = subsets.beta_init[subs];
		const double route = subsets.route_len[subs];

		int days_ub = maxDaysTruckChanceConstraint(subset, exp_dem, var_dem, params.gamma, params.Q);
		for (std::size_t i = 0; i < n_cust; ++i)
		{
			if (subset[i] != 0)
			{
				days_ub = std::min(days_ub, stock_info.max_days_stock[i]);
			}
		}

		for (std::size_t idx = 0; idx < catalog.max_wait.size(); ++idx)
		{
			if (catalog.max_wait[idx] > days_ub)
			{
				continue;
			}

			const auto &sched = catalog.schedules[idx];
			const auto &bef = catalog.freq_bef[idx];
			const auto &aft = catalog.freq_aft[idx];
			const auto &periods = catalog.freq_nonzero[idx];
			const std::size_t count_rep = static_cast<std::size_t>(catalog.replenishment_count[idx]);

			const double cost_transp = (params.W + params.w * route) * static_cast<double>(count_rep);

			double cost_emerg = 0.0;
			for (std::size_t r = 0; r < count_rep; ++r)
			{
				const auto p_curr = static_cast<std::size_t>(periods[r]);
				const auto p_prev = static_cast<std::size_t>(periods[(r + count_rep - 1) % count_rep]);
				double exp_excess = -params.Q;
				double var_excess = 0.0;
				for (std::size_t c = 0; c < n_cust; ++c)
				{
					if (subset[c] != 0)
					{
						exp_excess +=
						  stock_info.stocks[p_curr][c] - (stock_info.stocks[p_prev][c] - static_cast<double>(p_prev) * exp_dem[c]);
						var_excess += static_cast<double>(p_prev) * var_dem[c];
					}
				}
				cost_emerg += params.e * expectedPositivePartNormal(exp_excess, std::sqrt(var_excess));
			}

			double cost_hold = 0.0;
			for (std::size_t c = 0; c < n_cust; ++c)
			{
				if (subset[c] == 0)
				{
					continue;
				}
				for (std::size_t r = 0; r < count_rep; ++r)
				{
					const auto p_len = static_cast<std::size_t>(periods[r]);
					for (std::size_t day = 0; day < p_len; ++day)
					{
						const double d0 = static_cast<double>(day);
						const double d1 = static_cast<double>(day + 1);
						cost_hold += params.h * expectedPositivePartNormal(
						                          stock_info.stocks[p_len][c] - d0 * exp_dem[c], std::sqrt(d0 * var_dem[c]));
						cost_hold += params.h * expectedPositivePartNormal(
						                          stock_info.stocks[p_len][c] - d1 * exp_dem[c], std::sqrt(d1 * var_dem[c]));
					}
				}
			}
			cost_hold *= 0.5;

			std::vector<double> exp_outflow(week_days, 0.0);
			std::vector<double> var_outflow(week_days, 0.0);
			for (std::size_t t = 0; t < week_days; ++t)
			{
				const auto p_aft = static_cast<std::size_t>(aft[t]);
				const auto p_bef = static_cast<std::size_t>(bef[t]);
				for (std::size_t c = 0; c < n_cust; ++c)
				{
					if (subset[c] != 0)
					{
						exp_outflow[t] +=
						  stock_info.stocks[p_aft][c] - (stock_info.stocks[p_bef][c] - static_cast<double>(p_bef) * exp_dem[c]);
						var_outflow[t] += static_cast<double>(p_bef) * var_dem[c];
					}
				}
			}

			pool.beta_j.push_back(subset);
			pool.f_j.push_back(cost_transp + cost_emerg + cost_hold);
			pool.transport.push_back(cost_transp);
			pool.emergency.push_back(cost_emerg);
			pool.holding.push_back(cost_hold);
			pool.schedules.push_back(sched);
			pool.periods_aft.push_back(aft);
			pool.periods_bef.push_back(bef);
			pool.route_len.push_back(route);
			pool.delta_j.push_back(std::move(exp_outflow));
			pool.var_j.push_back(std::move(var_outflow));
			pool.route_nodes.push_back(subsets.route_nodes[subs]);
		}
	}

	return pool;
}

} // namespace scirp
