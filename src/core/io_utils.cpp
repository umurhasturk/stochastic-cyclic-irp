#include "scirp/core/io_utils.hpp"

#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace scirp
{

void appendRow(const std::string &file_name, const std::vector<double> &row)
{
	std::ofstream out(file_name, std::ios::app);
	if (!out)
	{
		throw std::runtime_error("Failed to open output file: " + file_name);
	}
	out << std::setprecision(10);
	for (std::size_t i = 0; i < row.size(); ++i)
	{
		if (i > 0)
		{
			out << '\t';
		}
		out << row[i];
	}
	out << '\n';
}

} // namespace scirp
