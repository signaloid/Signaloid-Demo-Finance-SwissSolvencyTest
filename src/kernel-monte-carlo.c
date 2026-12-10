/*
 *	Copyright (c) 2025-2026, Signaloid.
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a copy
 *	of this software and associated documentation files (the "Software"), to deal
 *	in the Software without restriction, including without limitation the rights
 *	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *	copies of the Software, and to permit persons to whom the Software is
 *	furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in all
 *	copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *	SOFTWARE.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <uxhw.h>
#include "kernel-monte-carlo.h"
#include "kernel.h"
#include "common.h"

/*
 *	Smallest pivot of the Cholesky decomposition of the LSMC normal equations.
 *	A smaller pivot is replaced by this value, which regularises the system.
 */
static const double kSstDemoLsmcRegularisation = 1e-10;

/**
 *	@brief	Comparison function for `qsort`, ascending order.
 */
static int
compareDouble(const void * a, const void *  b)
{
	const double    da  = *(const double *) a;
	const double    db  = *(const double *) b;

	if (da < db)
	{
		return -1;
	}

	if (da > db)
	{
		return 1;
	}

	return 0;
}

/**
 *	@brief	Sorted copy of the losses, ascending. The caller frees it.
 */
static double *
sortedCopy(
	const double *  losses,
	size_t          numberOfLosses)
{
	double * sortedLosses = (double *) checkedMalloc(numberOfLosses * sizeof(double), __FILE__, __LINE__);

	memcpy(sortedLosses, losses, numberOfLosses * sizeof(double));
	qsort(sortedLosses, numberOfLosses, sizeof(double), compareDouble);

	return sortedLosses;
}

/**
 *	@brief	Value-at-Risk at confidence level alpha, the alpha-quantile of the
 *		loss samples: the ceil(alpha N)-th order statistic.
 *
 *		Reference: Glasserman (2004), Section 9.2
 *
 *	@param	losses		: Loss samples (positive = loss).
 *	@param	numberOfLosses	: Number of samples, at least one.
 *	@param	alpha		: Confidence level, in (0, 1).
 *	@return			: VaR_alpha.
 */
static double
calculateValueAtRisk(
	const double *  losses,
	size_t          numberOfLosses,
	double          alpha)
{
	double *    sortedLosses    = sortedCopy(losses, numberOfLosses);
	size_t      varIndex        = (size_t) ceil(alpha * (double) numberOfLosses);
	double      valueAtRisk;

	if (varIndex == 0)
	{
		varIndex = 1;
	}

	if (varIndex > numberOfLosses)
	{
		varIndex = numberOfLosses;
	}

	valueAtRisk = sortedLosses[varIndex - 1];
	free(sortedLosses);

	return valueAtRisk;
}

/**
 *	@brief	Expected Shortfall at confidence level alpha,
 *		ES_alpha(L) = E[L | L > VaR_alpha(L)], estimated as the mean of
 *		the m = ceil((1 - alpha) N) largest losses.
 *
 *		Reference: Acerbi & Tasche (2002), Theorem 2.6; McNeil et al. (2015)
 *
 *	@param	losses		: Loss samples (positive = loss).
 *	@param	numberOfLosses	: Number of samples, at least one.
 *	@param	alpha		: Confidence level, in (0, 1).
 *	@return			: ES_alpha.
 */
static double
calculateExpectedShortfall(
	const double *  losses,
	size_t          numberOfLosses,
	double          alpha)
{
	double *    sortedLosses;
	size_t      tailCount   = (size_t) ceil((1.0 - alpha) * (double) numberOfLosses);
	double      tailSum     = 0.0;

	if (tailCount == 0)
	{
		tailCount = 1;
	}

	sortedLosses = sortedCopy(losses, numberOfLosses);

	for (size_t ii = numberOfLosses - tailCount; ii < numberOfLosses; ii++)
	{
		tailSum += sortedLosses[ii];
	}

	free(sortedLosses);

	return tailSum / (double) tailCount;
}

/**
 *	@brief	Capital allocation by the Euler principle. Each line of business
 *		gets its expected loss in the scenarios where the total loss
 *		exceeds its Value-at-Risk, ESC_i = E[L_i | L_total > VaR_alpha(L_total)],
 *		so that the allocations add up to the total Expected Shortfall.
 *
 *		Reference: McNeil et al. (2015), Section 6.3; Tasche (2008)
 *
 *	@param	lineOfBusinessSamples	: Samples per line of business, `kSstDemoNumLinesOfBusiness` arrays of `numberOfSamples`.
 *	@param	numberOfSamples		: Number of samples.
 *	@param	totalEs			: Total Expected Shortfall, used for an equal split if the tail is empty.
 *	@param	allocations		: Receives `kSstDemoNumLinesOfBusiness` allocations.
 */
static void
calculateEulerCapitalAllocation(
	double * *  lineOfBusinessSamples,
	size_t      numberOfSamples,
	double      totalEs,
	double *    allocations)
{
	double *    totalLosses = (double *) checkedMalloc(numberOfSamples * sizeof(double), __FILE__, __LINE__);
	double      tailSums[kSstDemoNumLinesOfBusiness] = { 0 };
	size_t      tailCount = 0;
	double      varThreshold;

	for (size_t ii = 0; ii < numberOfSamples; ii++)
	{
		totalLosses[ii] = 0.0;

		for (size_t jj = 0; jj < kSstDemoNumLinesOfBusiness; jj++)
		{
			totalLosses[ii] += lineOfBusinessSamples[jj][ii];
		}
	}

	varThreshold = calculateValueAtRisk(totalLosses, numberOfSamples, kSstDemoConfidenceAlpha);

	for (size_t ii = 0; ii < numberOfSamples; ii++)
	{
		if (totalLosses[ii] > varThreshold)
		{
			tailCount++;

			for (size_t jj = 0; jj < kSstDemoNumLinesOfBusiness; jj++)
			{
				tailSums[jj] += lineOfBusinessSamples[jj][ii];
			}
		}
	}

	for (size_t jj = 0; jj < kSstDemoNumLinesOfBusiness; jj++)
	{
		allocations[jj] = (tailCount > 0) ? (tailSums[jj] / (double) tailCount) : (totalEs / (double) kSstDemoNumLinesOfBusiness);
	}

	free(totalLosses);

	return;
}

/**
 *	@brief	Probabilist's Hermite polynomial He_n(x), by the recurrence
 *		He_n(x) = x He_{n-1}(x) - (n - 1) He_{n-2}(x). Hermite
 *		polynomials are orthogonal under the standard normal weight, so
 *		they are a natural regression basis for a normal risk factor.
 *
 *		Reference: Glasserman & Yu (2004); Stentoft (2004)
 */
static double
hermitePolynomial(double x, size_t nn)
{
	double  hPrevPrev;
	double  hPrev;
	double  hCurr;

	if (nn == 0)
	{
		return 1.0;
	}

	if (nn == 1)
	{
		return x;
	}

	hPrevPrev   = 1.0;
	hPrev       = x;
	hCurr       = 0.0;

	for (size_t kk = 2; kk <= nn; kk++)
	{
		hCurr       = x * hPrev - ((double) kk - 1.0) * hPrevPrev;
		hPrevPrev   = hPrev;
		hPrev       = hCurr;
	}

	return hCurr;
}

/**
 *	@brief	Least-squares Monte Carlo regression. Fits
 *		E[Y | X = x] ~ sum_k beta_k He_k(x) by solving the normal equations
 *		(X'X) beta = X'y with a Cholesky decomposition.
 *
 *		Reference: Longstaff & Schwartz (2001), Section II; Golub & Van Loan (2013), Chapter 5
 *
 *	@param	xValues		: Explanatory samples.
 *	@param	yValues		: Response samples.
 *	@param	numberOfSamples	: Number of samples.
 *	@param	beta		: Receives `kSstDemoLsmcBasisFunctions` coefficients.
 *	@return			: `kCommonConstantReturnTypeError` if there are fewer samples than basis functions.
 */
static CommonConstantReturnType
fitLsmcRegression(
	const double *  xValues,
	const double *  yValues,
	size_t          numberOfSamples,
	double *        beta)
{
	const size_t    numberOfBasisFunctions = kSstDemoLsmcBasisFunctions;
	double          basisValues[kSstDemoLsmcBasisFunctions];
	double          xtx[kSstDemoLsmcBasisFunctions * kSstDemoLsmcBasisFunctions] = { 0 };
	double          xty[kSstDemoLsmcBasisFunctions] = { 0 };
	double          cholesky[kSstDemoLsmcBasisFunctions * kSstDemoLsmcBasisFunctions] = { 0 };
	double          zz[kSstDemoLsmcBasisFunctions];
	double          sum;
	double          diagonal;

	if (numberOfSamples < numberOfBasisFunctions)
	{
		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Accumulate the lower triangle of X'X, and X'y.
	 */
	for (size_t ii = 0; ii < numberOfSamples; ii++)
	{
		for (size_t kk = 0; kk < numberOfBasisFunctions; kk++)
		{
			basisValues[kk] = hermitePolynomial(xValues[ii], kk);
		}

		for (size_t jj = 0; jj < numberOfBasisFunctions; jj++)
		{
			for (size_t kk = 0; kk <= jj; kk++)
			{
				xtx[jj * numberOfBasisFunctions + kk] += basisValues[jj] * basisValues[kk];
			}
		}

		for (size_t jj = 0; jj < numberOfBasisFunctions; jj++)
		{
			xty[jj] += basisValues[jj] * yValues[ii];
		}
	}

	/*
	 *	Cholesky decomposition of X'X = L L'. Only the lower triangle of X'X
	 *	is read.
	 */
	for (size_t jj = 0; jj < numberOfBasisFunctions; jj++)
	{
		sum = xtx[jj * numberOfBasisFunctions + jj];

		for (size_t kk = 0; kk < jj; kk++)
		{
			sum -= cholesky[jj * numberOfBasisFunctions + kk] * cholesky[jj * numberOfBasisFunctions + kk];
		}

		if (sum <= kSstDemoLsmcRegularisation)
		{
			sum = kSstDemoLsmcRegularisation;
		}

		diagonal = sqrt(sum);
		cholesky[jj * numberOfBasisFunctions + jj] = diagonal;

		for (size_t ii = jj + 1; ii < numberOfBasisFunctions; ii++)
		{
			sum = xtx[ii * numberOfBasisFunctions + jj];

			for (size_t kk = 0; kk < jj; kk++)
			{
				sum -= cholesky[ii * numberOfBasisFunctions + kk] * cholesky[jj * numberOfBasisFunctions + kk];
			}

			cholesky[ii * numberOfBasisFunctions + jj] = sum / diagonal;
		}
	}

	/*
	 *	Forward substitution, L zz = X'y.
	 */
	for (size_t ii = 0; ii < numberOfBasisFunctions; ii++)
	{
		sum = xty[ii];

		for (size_t jj = 0; jj < ii; jj++)
		{
			sum -= cholesky[ii * numberOfBasisFunctions + jj] * zz[jj];
		}

		zz[ii] = sum / cholesky[ii * numberOfBasisFunctions + ii];
	}

	/*
	 *	Backward substitution, L' beta = zz.
	 */
	for (size_t ii = numberOfBasisFunctions; ii > 0; ii--)
	{
		const size_t index = ii - 1;

		sum = zz[index];

		for (size_t jj = index + 1; jj < numberOfBasisFunctions; jj++)
		{
			sum -= cholesky[jj * numberOfBasisFunctions + index] * beta[jj];
		}

		beta[index] = sum / cholesky[index * numberOfBasisFunctions + index];
	}

	return kCommonConstantReturnTypeSuccess;
}

/**
 *	@brief	Prediction of the fitted LSMC regression, sum_k beta_k He_k(x).
 */
static double
predictLsmc(
	const double *  beta,
	double          x)
{
	double prediction = 0.0;

	for (size_t kk = 0; kk < kSstDemoLsmcBasisFunctions; kk++)
	{
		prediction += beta[kk] * hermitePolynomial(x, kk);
	}

	return prediction;
}

/**
 *	@brief	Print the LSMC regression fit (coefficients, R-squared and RMSE).
 */
static void
printLsmcRegression(
	FILE *          out,
	const double *  xSamples,
	const double *  ySamples,
	size_t          numberOfSamples)
{
	double  beta[kSstDemoLsmcBasisFunctions];
	double  yMean   = 0.0;
	double  ssTot   = 0.0;
	double  ssRes   = 0.0;
	double  residual;

	if (fitLsmcRegression(xSamples, ySamples, numberOfSamples, beta) != kCommonConstantReturnTypeSuccess)
	{
		fprintf(stderr, "Error: LSMC fit failed: Invalid parameter value\n");

		return;
	}

	for (size_t ii = 0; ii < numberOfSamples; ii++)
	{
		yMean += ySamples[ii];
	}

	yMean /= (double) numberOfSamples;

	for (size_t ii = 0; ii < numberOfSamples; ii++)
	{
		residual    = ySamples[ii] - predictLsmc(beta, xSamples[ii]);
		ssRes       += residual * residual;
		ssTot       += (ySamples[ii] - yMean) * (ySamples[ii] - yMean);
	}

	fprintf(out, "\n  LSMC Regression Results:\n");
	fprintf(out, "  Basis functions: %d (Hermite polynomials)\n", kSstDemoLsmcBasisFunctions);

	for (size_t kk = 0; kk < kSstDemoLsmcBasisFunctions; kk++)
	{
		fprintf(out, "    beta_%zu = %.6f\n", kk, beta[kk]);
	}

	fprintf(out, "  R-squared: %.6f\n", (ssTot > 0.0) ? (1.0 - ssRes / ssTot) : 0.0);
	fprintf(out, "  RMSE: %.4f\n", sqrt(ssRes / (double) numberOfSamples));

	return;
}

/**
 *	@brief	Print the Euler capital allocation of the total 99% Expected Shortfall.
 */
static void
printCapitalAllocation(
	FILE *      out,
	double * *  lineOfBusinessSamples,
	double *    totalLossSamples,
	size_t      numberOfSamples)
{
	const double    totalEs = calculateExpectedShortfall(totalLossSamples, numberOfSamples, kSstDemoConfidenceAlpha);
	double          allocations[kSstDemoNumLinesOfBusiness];
	double          allocationSum = 0.0;

	calculateEulerCapitalAllocation(lineOfBusinessSamples, numberOfSamples, totalEs, allocations);

	fprintf(out, "\n  Capital Allocation (Euler Principle):\n");
	fprintf(out, "  Total 99%% ES: %.4f\n", totalEs);

	for (size_t ii = 0; ii < kSstDemoNumLinesOfBusiness; ii++)
	{
		fprintf(
			out, "    LoB %zu: %.4f (%.1f%%)\n",
			ii, allocations[ii],
			(totalEs > 0.0) ? (allocations[ii] / totalEs * 100.0) : 0.0
		);
		allocationSum += allocations[ii];
	}

	fprintf(out, "    Sum of allocations: %.4f\n", allocationSum);

	return;
}

void
sampleSelectedOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples)
{
	double * *  lineOfBusinessSamples   = NULL;
	double *    lsmcXSamples            = NULL;
	double *    losses                  = NULL;
	double      expectedShortfall;

	/*
	 *	The detailed results go to standard error in JSON output mode, so that
	 *	standard output holds only the JSON document.
	 */
	FILE * out = parameters->isOutputJSONMode ? stderr : stdout;

	/*
	 *	Capital allocation (-S 4) and LSMC (-S 5) post-processing need the
	 *	per-sample inputs as well as the output samples.
	 */
	if (outputSelect == kOutputVariableIndexCapitalAllocation)
	{
		lineOfBusinessSamples = (double * *) checkedMalloc(kSstDemoNumLinesOfBusiness * sizeof(double *), __FILE__, __LINE__);

		for (size_t ii = 0; ii < kSstDemoNumLinesOfBusiness; ii++)
		{
			lineOfBusinessSamples[ii] = (double *) checkedMalloc(numberOfMonteCarloIterations * sizeof(double), __FILE__, __LINE__);
		}
	}
	else if (outputSelect == kOutputVariableIndexLsmcPrediction)
	{
		lsmcXSamples = (double *) checkedMalloc(numberOfMonteCarloIterations * sizeof(double), __FILE__, __LINE__);
	}

	for (size_t sampleIndex = 0; sampleIndex < numberOfMonteCarloIterations; sampleIndex++)
	{
		switch (outputSelect)
		{
			/*
			 *	Market Risk P&L (-S 0) and ES (-S 1). The ES is computed after the
			 *	loop from the P&L samples.
			 */
			case kOutputVariableIndexMarketRiskPnl:
			case kOutputVariableIndexMarketRiskEs:
			{
				double correlatedNormals[kSstDemoNumRiskFactors];

				sampleMarketRiskNormals(parameters, correlatedNormals);
				monteCarloOutputSamples[sampleIndex] = calculateMarketRiskPnl(correlatedNormals);

				break;
			}

			/*
			 *	Aggregated Loss (-S 2) and ES (-S 3). The ES is computed after the
			 *	loop from the loss samples.
			 */
			case kOutputVariableIndexAggregatedLoss:
			case kOutputVariableIndexAggregatedEs:
			{
				const double    z1  = UxHwDoubleGaussDist(0.0, 1.0);
				const double    z2  = UxHwDoubleGaussDist(0.0, 1.0);

				monteCarloOutputSamples[sampleIndex] = calculateAggregatedLossFromNormals(z1, z2);

				break;
			}

			case kOutputVariableIndexCapitalAllocation:
			{
				double lineOfBusinessLosses[kSstDemoNumLinesOfBusiness];

				for (size_t ii = 0; ii < kSstDemoNumLinesOfBusiness; ii++)
				{
					lineOfBusinessLosses[ii]                = drawLineOfBusinessLoss(ii);
					lineOfBusinessSamples[ii][sampleIndex]  = lineOfBusinessLosses[ii];
				}

				monteCarloOutputSamples[sampleIndex] = calculateCapitalAllocationTotalLoss(lineOfBusinessLosses);

				break;
			}

			case kOutputVariableIndexLsmcPrediction:
			{
				const double    x       = UxHwDoubleGaussDist(0.0, 1.0);
				const double    epsilon = UxHwDoubleGaussDist(0.0, kSstDemoLsmcNoiseStd);

				lsmcXSamples[sampleIndex]               = x;
				monteCarloOutputSamples[sampleIndex]    = calculateLsmcPrediction(x, epsilon);

				break;
			}

			default:
			{
				break;
			}
		}
	}

	/*
	 *	Post-processing of the collected samples.
	 */
	switch (outputSelect)
	{
		/*
		 *	Expected Shortfall is a scalar risk measure, not a per-sample
		 *	distribution. It goes to `outputVariables` and to the first sample,
		 *	which is the only one `main()` reports for a scalar output. The
		 *	market risk losses are the negated P&L samples.
		 */
		case kOutputVariableIndexMarketRiskEs:
		{
			losses = (double *) checkedMalloc(numberOfMonteCarloIterations * sizeof(double), __FILE__, __LINE__);

			for (size_t ii = 0; ii < numberOfMonteCarloIterations; ii++)
			{
				losses[ii] = -monteCarloOutputSamples[ii];
			}

			expectedShortfall = calculateExpectedShortfall(losses, numberOfMonteCarloIterations, kSstDemoConfidenceAlpha);
			free(losses);

			fprintf(out, "\n  99%% Expected Shortfall (Market Risk): %.4f\n", expectedShortfall);
			outputVariables[outputSelect]   = expectedShortfall;
			monteCarloOutputSamples[0]      = expectedShortfall;

			break;
		}

		case kOutputVariableIndexAggregatedEs:
		{
			expectedShortfall = calculateExpectedShortfall(monteCarloOutputSamples, numberOfMonteCarloIterations, kSstDemoConfidenceAlpha);

			fprintf(out, "\n  99%% Expected Shortfall (Aggregated): %.4f\n", expectedShortfall);
			outputVariables[outputSelect]   = expectedShortfall;
			monteCarloOutputSamples[0]      = expectedShortfall;

			break;
		}

		case kOutputVariableIndexCapitalAllocation:
		{
			printCapitalAllocation(out, lineOfBusinessSamples, monteCarloOutputSamples, numberOfMonteCarloIterations);

			for (size_t ii = 0; ii < kSstDemoNumLinesOfBusiness; ii++)
			{
				free(lineOfBusinessSamples[ii]);
			}

			free(lineOfBusinessSamples);

			break;
		}

		case kOutputVariableIndexLsmcPrediction:
		{
			printLsmcRegression(out, lsmcXSamples, monteCarloOutputSamples, numberOfMonteCarloIterations);
			free(lsmcXSamples);

			break;
		}

		default:
		{
			break;
		}
	}

	return;
}
