// Normal distribution utilities: PDF, CDF, Acklam inverse-normal quantile,
// and truncated expectations.
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace scirp
{

inline double normalPdf(double z)
{
	return std::exp(-0.5 * z * z) / std::sqrt(2.0 * std::numbers::pi);
}

inline double normalCdf(double z)
{
	return 0.5 * std::erfc(-z / std::numbers::sqrt2);
}

// Inverse standard normal CDF via Peter J. Acklam's rational approximation
// (maximum relative error < 1.15e-9 across (0, 1)).
inline double normalQuantile(double p)
{
	if (p <= 0.0 || p >= 1.0)
	{
		if (p == 0.0)
		{
			return -std::numeric_limits<double>::infinity();
		}
		if (p == 1.0)
		{
			return std::numeric_limits<double>::infinity();
		}
		throw std::domain_error("normalQuantile: probability must lie in [0, 1].");
	}

	static constexpr double kA1 = -3.969683028665376e+01;
	static constexpr double kA2 = 2.209460984245205e+02;
	static constexpr double kA3 = -2.759285104469687e+02;
	static constexpr double kA4 = 1.383577518672690e+02;
	static constexpr double kA5 = -3.066479806614716e+01;
	static constexpr double kA6 = 2.506628277459239e+00;

	static constexpr double kB1 = -5.447609879822406e+01;
	static constexpr double kB2 = 1.615858368580409e+02;
	static constexpr double kB3 = -1.556989798598866e+02;
	static constexpr double kB4 = 6.680131188771972e+01;
	static constexpr double kB5 = -1.328068155288572e+01;

	static constexpr double kC1 = -7.784894002430293e-03;
	static constexpr double kC2 = -3.223964580411365e-01;
	static constexpr double kC3 = -2.400758277161838e+00;
	static constexpr double kC4 = -2.549732539343734e+00;
	static constexpr double kC5 = 4.374664141464968e+00;
	static constexpr double kC6 = 2.938163982698783e+00;

	static constexpr double kD1 = 7.784695709041462e-03;
	static constexpr double kD2 = 3.224671290700398e-01;
	static constexpr double kD3 = 2.445134137142996e+00;
	static constexpr double kD4 = 3.754408661907416e+00;

	static constexpr double kPLow = 0.02425;
	static constexpr double kPHigh = 1.0 - kPLow;

	if (p < kPLow)
	{
		const double q = std::sqrt(-2.0 * std::log(p));
		return (((((kC1 * q + kC2) * q + kC3) * q + kC4) * q + kC5) * q + kC6) /
		       ((((kD1 * q + kD2) * q + kD3) * q + kD4) * q + 1.0);
	}
	if (p <= kPHigh)
	{
		const double q = p - 0.5;
		const double r = q * q;
		return (((((kA1 * r + kA2) * r + kA3) * r + kA4) * r + kA5) * r + kA6) * q /
		       (((((kB1 * r + kB2) * r + kB3) * r + kB4) * r + kB5) * r + 1.0);
	}
	const double q = std::sqrt(-2.0 * std::log(1.0 - p));
	return -(((((kC1 * q + kC2) * q + kC3) * q + kC4) * q + kC5) * q + kC6) /
	       ((((kD1 * q + kD2) * q + kD3) * q + kD4) * q + 1.0);
}

inline double normalQuantile(double p, double mean, double stddev)
{
	return mean + stddev * normalQuantile(p);
}

// E[max(X, 0)] for X ~ N(mu, sigma^2).
inline double expectedPositivePartNormal(double mu, double sigma)
{
	if (sigma <= 0.0)
	{
		return std::max(mu, 0.0);
	}
	const double z = mu / sigma;
	return mu * normalCdf(z) + sigma * normalPdf(z);
}

// E[max(-X, 0)] = E[max(X, 0)] - mu for X ~ N(mu, sigma^2).
inline double expectedNegativePartNormal(double mu, double sigma)
{
	if (sigma <= 0.0)
	{
		return std::max(-mu, 0.0);
	}
	const double z = mu / sigma;
	return (mu / 2.0) * (-1.0 + std::erf(z / std::numbers::sqrt2)) + sigma * normalPdf(z);
}

} // namespace scirp
