// Cyclic replenishment schedule enumeration and wrap-around period lengths.
#pragma once

#include <cstddef>
#include <vector>

namespace scirp
{

struct ScheduleCatalog
{
	std::vector<std::vector<int>> schedules;    // binary visit patterns over week_days
	std::vector<std::vector<int>> freq_bef;     // days since previous visit at each visit day
	std::vector<std::vector<int>> freq_aft;     // days until next visit at each visit day
	std::vector<std::vector<int>> freq_nonzero; // compact list of inter-visit intervals
	std::vector<int> max_wait;                  // max inter-visit interval per schedule
	std::vector<int> replenishment_count;       // visits per cycle
};

std::vector<int> decToBinary(std::size_t val, std::size_t bits);
std::vector<int> computePeriodsBefore(const std::vector<int> &schedule);
std::vector<int> computePeriodsAfter(const std::vector<int> &schedule);
ScheduleCatalog generateSchedules(std::size_t week_days);

bool isAllOnes(const std::vector<int> &vec);
bool isAllOnes(const std::vector<std::vector<int>> &mat);

} // namespace scirp
