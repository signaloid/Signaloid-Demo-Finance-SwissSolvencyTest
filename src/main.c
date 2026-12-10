/*
 *	Copyright (c) 2024-2026, Signaloid.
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
#include <time.h>
#include <stdbool.h>
#include <uxhw.h>
#include "utilities.h"
#include "kernel.h"
#include "common.h"

int
main(int argc, char *  argv[])
{
	CommandLineArguments        arguments;
	double *                    monteCarloOutputSamples = NULL;
	clock_t                     start = 0;
	clock_t                     end;
	clock_t                     cpuTimeInClockTicks = 0;
	double                      outputVariables[kOutputVariableIndexMax] = { 0 };
	const char *                applicationDescription = "Swiss Solvency Test";
	const char *                outputVariableNames[kOutputVariableIndexMax] = {
		[kOutputVariableIndexMarketRiskPnl]     = "marketRiskPnl",
		[kOutputVariableIndexMarketRiskEs]      = "marketRiskEs",
		[kOutputVariableIndexAggregatedLoss]    = "aggregatedLoss",
		[kOutputVariableIndexAggregatedEs]      = "aggregatedEs",
		[kOutputVariableIndexCapitalAllocation] = "capitalAllocation",
		[kOutputVariableIndexLsmcPrediction]    = "lsmcPrediction",
	};
	const char *                outputVariableDescriptions[kOutputVariableIndexMax] = {
		[kOutputVariableIndexMarketRiskPnl]     = "Market Risk P&L (delta-gamma)",
		[kOutputVariableIndexMarketRiskEs]      = "Market Risk Expected Shortfall (99%)",
		[kOutputVariableIndexAggregatedLoss]    = "Aggregated Loss (market + insurance)",
		[kOutputVariableIndexAggregatedEs]      = "Aggregated Expected Shortfall (99%)",
		[kOutputVariableIndexCapitalAllocation] = "Capital Allocation (total LoB loss)",
		[kOutputVariableIndexLsmcPrediction]    = "LSMC Prediction (polynomial + noise)",
	};
	kOutputVariableTypeIndex    outputVariableTypes[kOutputVariableIndexMax] = {
		[kOutputVariableIndexMarketRiskPnl]     = kOutputVariableTypeDistribution,
		[kOutputVariableIndexMarketRiskEs]      = kOutputVariableTypeScalar,
		[kOutputVariableIndexAggregatedLoss]    = kOutputVariableTypeDistribution,
		[kOutputVariableIndexAggregatedEs]      = kOutputVariableTypeScalar,
		[kOutputVariableIndexCapitalAllocation] = kOutputVariableTypeDistribution,
		[kOutputVariableIndexLsmcPrediction]    = kOutputVariableTypeDistribution,
	};
	MeanAndVariance             meanAndVariance;

	/*
	 *	Get command-line arguments.
	 */
	if (getCommandLineArguments(argc, argv, &arguments) != kCommonConstantReturnTypeSuccess)
	{
		return EXIT_FAILURE;
	}

	/*
	 *	Pre-compute the Cholesky factor of the market risk correlation matrix,
	 *	outside the timed region.
	 */
	if (setupMarketRiskCholesky(&arguments.kernelParameters) != kCommonConstantReturnTypeSuccess)
	{
		return EXIT_FAILURE;
	}

	/*
	 *	Allocate for `monteCarloOutputSamples` if in Monte Carlo mode.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		monteCarloOutputSamples = (double *) checkedMalloc(
			arguments.common.numberOfMonteCarloIterations * sizeof(double),
			__FILE__,
			__LINE__
		);
	}

	const bool isScalarOutputSelected = isSelectedOutputScalar(&arguments.common, outputVariableTypes, kOutputVariableIndexMax);

	/*
	 *	Start timing.
	 */
	start = clock();

	/*
	 *	Dispatch to the mode-specific kernel. The Monte Carlo loop lives inside
	 *	`calculateOutputMonteCarlo`. UxHw mode runs a single distributional
	 *	execution inside `calculateOutputUxHw`.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		calculateOutputMonteCarlo(
			&arguments.kernelParameters,
			arguments.common.outputSelect,
			arguments.common.numberOfMonteCarloIterations,
			outputVariables,
			monteCarloOutputSamples
		);

		/*
		 *	Scalar outputs are already in `outputVariables`. Otherwise, report the
		 *	mean of the samples as the output variable.
		 */
		if (!isScalarOutputSelected)
		{
			meanAndVariance = calculateMeanAndVarianceOfDoubleSamples(
				monteCarloOutputSamples,
				arguments.common.numberOfMonteCarloIterations
			);
			outputVariables[arguments.common.outputSelect] = meanAndVariance.mean;
		}
	}
	else
	{
		calculateOutputUxHw(&arguments.kernelParameters, arguments.common.outputSelect, outputVariables);
	}

	/*
	 *	Stop timing.
	 */
	end                 = clock();
	cpuTimeInClockTicks = end - start;

	/*
	 *	Print json outputs if in JSON output mode.
	 */
	if (arguments.common.isOutputJSONMode)
	{
		printJSONFormattedOutput(
			&arguments.common,
			monteCarloOutputSamples,
			outputVariables,
			outputVariableDescriptions,
			kOutputVariableIndexMax,
			applicationDescription,
			outputVariableTypes
		);
	}
	else
	{
		printHumanConsumableOutput(
			&arguments.common,
			kOutputVariableIndexMax,
			outputVariables,
			outputVariableNames,
			outputVariableDescriptions,
			monteCarloOutputSamples,
			outputVariableTypes
		);
	}

	/*
	 *	Print timing result.
	 */
	if (arguments.common.isTimingEnabled)
	{
		printf("\nCPU time used: %lf seconds\n", ((double) cpuTimeInClockTicks) / CLOCKS_PER_SEC);
	}

	/*
	 *	Write output data.
	 */
	if (arguments.common.isWriteToFileEnabled)
	{
		if (writeOutputDoubleDistributionsToCSV(
				arguments.common.outputFilePath,
				outputVariables,
				outputVariableNames,
				kOutputVariableIndexMax
		))
		{
			return EXIT_FAILURE;
		}
	}

	/*
	 *	Save Monte Carlo outputs in "data.out" and free the sample buffer.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		saveMonteCarloDoubleDataToDataDotOutFile(
			monteCarloOutputSamples,
			((uint64_t) cpuTimeInClockTicks) * 1000000 / CLOCKS_PER_SEC,
			isScalarOutputSelected ? 1 : arguments.common.numberOfMonteCarloIterations
		);
	}
	free(monteCarloOutputSamples);

	return EXIT_SUCCESS;
}
