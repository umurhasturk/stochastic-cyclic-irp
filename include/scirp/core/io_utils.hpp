// Simple tab-separated output helper.
#pragma once

#include <string>
#include <vector>

namespace scirp
{

void appendRow(const std::string &file_name, const std::vector<double> &row);

} // namespace scirp
