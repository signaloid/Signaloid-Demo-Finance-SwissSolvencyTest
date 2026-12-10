/*
 *	Copyright (c) 2023-2026, Signaloid.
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

#pragma once

#include <stdlib.h>
#include <stdbool.h>
#include "common.h"

typedef enum
{
	kOutputVariableIndexMarketRiskPnl = 0,
	kOutputVariableIndexMarketRiskEs,
	kOutputVariableIndexAggregatedLoss,
	kOutputVariableIndexAggregatedEs,
	kOutputVariableIndexCapitalAllocation,
	kOutputVariableIndexLsmcPrediction,
	kOutputVariableIndexMax,
} OutputVariableIndex;

/*
 *	SST portfolio configuration constants.
 */
enum
{
	kSstDemoNumRiskFactors      = 5,
	kSstDemoNumLinesOfBusiness  = 4,
	kSstDemoLsmcBasisFunctions  = 5,
};

/*
 *	Confidence level of the Expected Shortfall (SST standard: 99%).
 */
#define kSstDemoConfidenceAlpha (0.99)

/*
 *	Standard deviation of the noise term of the LSMC prediction.
 */
#define kSstDemoLsmcNoiseStd (10.0)

/**
 *	@brief	Parameters consumed by the kernels. The caller populates it, so
 *		the kernels do not depend on the demo's `CommandLineArguments`.
 */
typedef struct
{
	/*
	 *	Lower-triangular Cholesky factor of the market risk correlation
	 *	matrix, in row-major order. Set by `setupMarketRiskCholesky()`.
	 */
	double marketRiskCholeskyFactor[kSstDemoNumRiskFactors * kSstDemoNumRiskFactors];

	/*
	 *	Whether the output is in JSON mode. The Monte Carlo post-processing
	 *	then writes its detailed results to standard error, so that standard
	 *	output holds only the JSON document.
	 */
	bool isOutputJSONMode;
} KernelParameters;

/**
 *	@brief	Compute the Cholesky factor of the market risk correlation matrix
 *		into `parameters`. Call it before either kernel.
 *
 *	@param	parameters	: Kernel parameters to fill.
 *	@return			: `kCommonConstantReturnTypeSuccess` if successful, else `kCommonConstantReturnTypeError`.
 */
CommonConstantReturnType
setupMarketRiskCholesky(KernelParameters * parameters);

/**
 *	@brief	Draw correlated standard normals for the market risk factors.
 *		Draws independent N(0,1) values and applies the Cholesky factor.
 *
 *	@param	parameters		: Kernel parameters, with the Cholesky factor set.
 *	@param	correlatedNormals	: Output array, one correlated normal per risk factor.
 */
void
sampleMarketRiskNormals(
	const KernelParameters *    parameters,
	double *                    correlatedNormals);

/**
 *	@brief	Market risk P&L by the delta-gamma approximation.
 *
 *	@param	correlatedNormals	: Correlated normals, one per risk factor.
 *	@return				: Portfolio P&L.
 */
double
calculateMarketRiskPnl(const double * correlatedNormals);

/**
 *	@brief	Copula-correlated aggregated loss (market + insurance) from two
 *		independent standard normals. The market normal is `z1`. The
 *		insurance normal is rho * z1 + sqrt(1 - rho^2) * z2, with
 *		rho = 0.15. The insurance loss is floored at zero.
 *
 *	@param	z1	: First independent N(0,1) value, the market normal.
 *	@param	z2	: Second independent N(0,1) value.
 *	@return		: Aggregated loss.
 */
double
calculateAggregatedLossFromNormals(
	double  z1,
	double  z2);

/**
 *	@brief	Draw the loss of one line of business, floored at zero.
 *
 *	@param	lineOfBusinessIndex	: Line of business, below `kSstDemoNumLinesOfBusiness`.
 *	@return				: Loss, with all sub-zero mass moved onto zero.
 */
double
drawLineOfBusinessLoss(size_t lineOfBusinessIndex);

/**
 *	@brief	Total loss across the lines of business.
 *
 *	@param	lineOfBusinessLosses	: Losses, `kSstDemoNumLinesOfBusiness` values.
 *	@return				: Total loss.
 */
double
calculateCapitalAllocationTotalLoss(const double * lineOfBusinessLosses);

/**
 *	@brief	LSMC prediction, y = 100 + 20 x + 5 x^2 + epsilon.
 *
 *	@param	x		: Standard normal explanatory variable.
 *	@param	epsilon		: Noise term.
 *	@return			: y.
 */
double
calculateLsmcPrediction(
	double  x,
	double  epsilon);

/**
 *	@brief	UxHw-mode calculation kernel. Computes the selected output(s) using
 *		distributional arithmetic in a single execution, so every `double`
 *		carries its full distribution. Expected Shortfall outputs are derived
 *		analytically from the distribution and are scalars.
 *
 *	@param	parameters	: Kernel parameters.
 *	@param	outputSelect	: Which output to compute, or `kOutputVariableIndexMax` for all.
 *	@param	outputVariables	: Array of size `kOutputVariableIndexMax` to fill.
 */
void
calculateOutputUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	double *                    outputVariables);

/**
 *	@brief	Monte Carlo calculation kernel. Runs
 *		`numberOfMonteCarloIterations` independent samples of the selected
 *		output into `monteCarloOutputSamples`, then post-processes them.
 *		Expected Shortfall outputs are computed from the samples and stored
 *		as scalars in `outputVariables`. Requires a single output to be selected.
 *
 *	@param	parameters			: Kernel parameters.
 *	@param	outputSelect			: Which output to compute.
 *	@param	numberOfMonteCarloIterations	: Number of Monte Carlo samples.
 *	@param	outputVariables			: Array of size `kOutputVariableIndexMax` to fill.
 *	@param	monteCarloOutputSamples		: Array of `numberOfMonteCarloIterations` doubles, filled with samples.
 */
void
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples);
