/*
 *	Copyright (c) 2026, Signaloid.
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

#include <stdbool.h>
#include <uxhw.h>
#include "kernel-uxhw.h"
#include "kernel.h"

/**
 *	@brief	Expected Shortfall ES_alpha(L) = E[L | L > VaR_alpha(L)] from a loss distribution.
 *
 *	This is the single-execution counterpart of the sample-based order-statistic ES that the
 *	Monte Carlo kernel computes. With the full loss distribution available in one pass, the 99%
 *	Value-at-Risk is the 0.99 quantile, and ES is the mean of the tail above it: the distribution
 *	is truncated to [VaR, supportMax] and its first moment is taken.
 *	`UxHwDoubleLimitDistributionSupport` renormalises the truncated tail, so the first moment is
 *	the conditional tail mean. See: https://docs.signaloid.io/docs/hardware-api/
 *
 *	@param	lossDistribution	: Distribution of losses (positive = loss).
 *	@return				: 99% Expected Shortfall, a scalar value.
 */
static double
calculateExpectedShortfallUxHw(double lossDistribution)
{
	const double    valueAtRisk         = UxHwDoubleQuantile(lossDistribution, kSstDemoConfidenceAlpha);
	const double    tailDistribution    = UxHwDoubleLimitDistributionSupport(
		lossDistribution,
		valueAtRisk,
		UxHwDoubleSupportMax(lossDistribution)
	);

	return UxHwDoubleNthMoment(tailDistribution, 1);
}

void
calculateSelectedOutputsUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	double *                    outputVariables)
{
	const bool calculateAllOutputs = (outputSelect == kOutputVariableIndexMax);

	/*
	 *	Market Risk P&L (-S 0): Delta-gamma approximation
	 *	Market Risk ES (-S 1): Same P&L distribution, ES derived analytically.
	 *	Losses are -P&L (positive = loss) and ES is the 99% conditional tail mean.
	 */
	if (calculateAllOutputs ||
	    (outputSelect == kOutputVariableIndexMarketRiskPnl) ||
	    (outputSelect == kOutputVariableIndexMarketRiskEs))
	{
		double correlatedNormals[kSstDemoNumRiskFactors];

		sampleMarketRiskNormals(parameters, correlatedNormals);

		const double pnl = calculateMarketRiskPnl(correlatedNormals);

		outputVariables[kOutputVariableIndexMarketRiskPnl]  = pnl;
		outputVariables[kOutputVariableIndexMarketRiskEs]   = calculateExpectedShortfallUxHw(-pnl);
	}

	/*
	 *	Aggregated Loss (-S 2): Copula-correlated market + insurance
	 *	Aggregated ES (-S 3): Same loss distribution, ES derived analytically.
	 *	`z1` feeds both the market term and the insurance normal. The floor at
	 *	zero (`fmax`) applies to each value of the distribution, so it folds
	 *	the sub-zero insurance mass (about 37%) onto zero, and the dependence
	 *	of both terms on `z1` keeps the 0.15 market-insurance correlation.
	 */
	if (calculateAllOutputs ||
	    (outputSelect == kOutputVariableIndexAggregatedLoss) ||
	    (outputSelect == kOutputVariableIndexAggregatedEs))
	{
		const double    z1              = UxHwDoubleGaussDist(0.0, 1.0);
		const double    z2              = UxHwDoubleGaussDist(0.0, 1.0);
		const double    aggregatedLoss  = calculateAggregatedLossFromNormals(z1, z2);

		outputVariables[kOutputVariableIndexAggregatedLoss] = aggregatedLoss;
		outputVariables[kOutputVariableIndexAggregatedEs]   = calculateExpectedShortfallUxHw(aggregatedLoss);
	}

	/*
	 *	Capital Allocation (-S 4): Sum of LoB losses, each floored at zero
	 */
	if (calculateAllOutputs || (outputSelect == kOutputVariableIndexCapitalAllocation))
	{
		double lineOfBusinessLosses[kSstDemoNumLinesOfBusiness];

		for (size_t ii = 0; ii < kSstDemoNumLinesOfBusiness; ii++)
		{
			lineOfBusinessLosses[ii] = drawLineOfBusinessLoss(ii);
		}

		outputVariables[kOutputVariableIndexCapitalAllocation] = calculateCapitalAllocationTotalLoss(lineOfBusinessLosses);
	}

	/*
	 *	LSMC Prediction (-S 5): Polynomial + noise
	 */
	if (calculateAllOutputs || (outputSelect == kOutputVariableIndexLsmcPrediction))
	{
		const double    x       = UxHwDoubleGaussDist(0.0, 1.0);
		const double    epsilon = UxHwDoubleGaussDist(0.0, kSstDemoLsmcNoiseStd);

		outputVariables[kOutputVariableIndexLsmcPrediction] = calculateLsmcPrediction(x, epsilon);
	}

	return;
}
