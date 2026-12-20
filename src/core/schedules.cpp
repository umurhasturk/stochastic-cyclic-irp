#include "scirp/core/schedules.hpp"

#include <algorithm>

namespace scirp
{

std::vector<int> decToBinary(std::size_t val, std::size_t bits)
{
	std::vector<int> out(bits, 0);
	for (std::size_t i = bits; i > 0 && val > 0; --i)
	{
		out[i - 1] = static_cast<int>(val % 2);
		val /= 2;
	}
	return out;
}

std::vector<int> computePeriodsBefore(const std::vector<int> &schedule)
{
	const std::size_t len = schedule.size();
	std::vector<int> result(len, 0);
	for (std::size_t i = 0; i < len; ++i)
	{
		if (schedule[i] == 0)
		{
			continue;
		}
		std::size_t count = 0;
		while (true)
		{
			++count;
			if (schedule[(i + len - (count % len)) % len] != 0)
			{
				result[i] = static_cast<int>(count);
				break;
			}
		}
	}
	return result;
}

std::vector<int> computePeriodsAfter(const std::vector<int> &schedule)
{
	const std::size_t len = schedule.size();
	std::vector<int> result(len, 0);
	for (std::size_t i = 0; i < len; ++i)
	{
		if (schedule[i] == 0)
		{
			continue;
		}
		std::size_t count = 0;
		while (true)
		{
			++count;
			if (schedule[(i + count) % len] != 0)
			{
				result[i] = static_cast<int>(count);
				break;
			}
		}
	}
	return result;
}

ScheduleCatalog generateSchedules(std::size_t week_days)
{
	ScheduleCatalog catalog;
	const std::size_t upper = std::size_t{1} << week_days;
	catalog.schedules.reserve(upper - 1);
	catalog.freq_bef.reserve(upper - 1);
	catalog.freq_aft.reserve(upper - 1);
	catalog.freq_nonzero.reserve(upper - 1);
	catalog.max_wait.reserve(upper - 1);
	catalog.replenishment_count.reserve(upper - 1);

	for (std::size_t mask = 1; mask < upper; ++mask)
	{
		auto sched = decToBinary(mask, week_days);
		auto bef = computePeriodsBefore(sched);
		auto aft = computePeriodsAfter(sched);

		std::vector<int> nz;
		for (int v : aft)
		{
			if (v > 0)
			{
				nz.push_back(v);
			}
		}
		const int longest = *std::max_element(nz.begin(), nz.end());
		const auto count = static_cast<int>(nz.size());

		catalog.schedules.push_back(std::move(sched));
		catalog.freq_bef.push_back(std::move(bef));
		catalog.freq_aft.push_back(std::move(aft));
		catalog.freq_nonzero.push_back(std::move(nz));
		catalog.max_wait.push_back(longest);
		catalog.replenishment_count.push_back(count);
	}

	return catalog;
}

bool isAllOnes(const std::vector<int> &vec)
{
	return std::all_of(vec.begin(), vec.end(), [](int v) { return v == 1; });
}

bool isAllOnes(const std::vector<std::vector<int>> &mat)
{
	return std::all_of(mat.begin(), mat.end(), [](const auto &row) { return isAllOnes(row); });
}

} // namespace scirp
