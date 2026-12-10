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

#include <stdio.h>
#include <math.h>
#include <uxhw.h>
#include "kernel.h"
#include "kernel-uxhw.h"
#include "kernel-monte-carlo.h"

/*
 *	Portfolio risk factor parameters.
 *
 *	Reference: FINMA SST Technical Documentation, Section 4.2
 */
static const double kSstDemoDelta[kSstDemoNumRiskFactors] = {
	-50000000.0,    /* Interest Rate CHF */
	30000000.0,     /* Swiss Equity SMI */
	25000000.0,     /* Real Estate Swiss */
	-20000000.0,    /* Credit Spread Corp */
	15000000.0      /* EUR/CHF FX Rate */
};

static const double kSstDemoGamma[kSstDemoNumRiskFactors] = {
	2000000.0,  /* Interest Rate CHF */
	-500000.0,  /* Swiss Equity SMI */
	0.0,        /* Real Estate Swiss */
	1000000.0,  /* Credit Spread Corp */
	0.0         /* EUR/CHF FX Rate */
};

static const double kSstDemoVolatility[kSstDemoNumRiskFactors] = {
	0.01,   /* Interest Rate: 1% (100bps) */
	0.20,   /* Equity: 20% annual vol */
	0.08,   /* Real Estate: 8% vol */
	0.005,  /* Credit Spread: 50bps vol */
	0.05    /* FX: 5% vol */
};

/*
 *	Market risk correlation matrix.
 *
 *	Reference: FINMA SST Technical Documentation, Appendix
 */
static const double kSstDemoMarketRiskCorrelation[kSstDemoNumRiskFactors][kSstDemoNumRiskFactors] = {
	{ 1.00,  0.10, -0.10, 0.30, -0.05 },
	{ 0.10,  1.00, 0.40,  0.20, 0.15  },
	{ -0.10, 0.40, 1.00,  0.10, 0.05  },
	{ 0.30,  0.20, 0.10,  1.00, 0.10  },
	{ -0.05, 0.15, 0.05,  0.10, 1.00  }
};

/*
 *	Risk aggregation parameters.
 *
 *	Reference: FINMA SST Technical Documentation on Aggregation
 */
static const double kSstDemoMarketRiskMean      = 0.0;
static const double kSstDemoMarketRiskStd       = 20000000.0;
static const double kSstDemoInsuranceRiskMean   = 5000000.0;
static const double kSstDemoInsuranceRiskStd    = 15000000.0;

/*
 *	Market-insurance correlation for risk aggregation (SST standard: 15%).
 */
static const double kSstDemoAggregationCorrelation = 0.15;

/*
 *	LSMC polynomial coefficients.
 *
 *	True relationship: E[Y|X] = 100 + 20*X + 5*X^2
 *
 *	Reference: Longstaff & Schwartz (2001)
 */
static const double kSstDemoLsmcIntercept   = 100.0;
static const double kSstDemoLsmcLinear      = 20.0;
static const double kSstDemoLsmcQuadratic   = 5.0;

/*
 *	Line of business loss parameters for capital allocation.
 */
static const double kSstDemoLobMean[kSstDemoNumLinesOfBusiness] = { 5000000.0, 8000000.0, 3000000.0, 10000000.0 };
static const double kSstDemoLobStd[kSstDemoNumLinesOfBusiness]  = { 10000000.0, 15000000.0, 12000000.0, 8000000.0 };

/*
 *	Smallest pivot accepted by the Cholesky decomposition. A smaller pivot
 *	means that the matrix is not positive definite.
 */
static const double kSstDemoCholeskyTolerance = 1e-10;


CommonConstantReturnType
setupMarketRiskCholesky(KernelParameters * parameters)
{
	double *    cholesky = parameters->marketRiskCholeskyFactor;
	double      sum;
	double      diagonal;

	/*
	 *	Cholesky-Banachiewicz: for each column jj, the diagonal
	 *	L[jj][jj] = sqrt(C[jj][jj] - sum_kk L[jj][kk]^2), then the entries below
	 *	it, L[ii][jj] = (C[ii][jj] - sum_kk L[ii][kk] L[jj][kk]) / L[jj][jj].
	 *
	 *	Reference: Golub & Van Loan (2013), "Matrix Computations", 4th ed.
	 */
	for (size_t ii = 0; ii < kSstDemoNumRiskFactors * kSstDemoNumRiskFactors; ii++)
	{
		cholesky[ii] = 0.0;
	}

	for (size_t jj = 0; jj < kSstDemoNumRiskFactors; jj++)
	{
		sum = kSstDemoMarketRiskCorrelation[jj][jj];

		for (size_t kk = 0; kk < jj; kk++)
		{
			sum -= cholesky[jj * kSstDemoNumRiskFactors + kk] * cholesky[jj * kSstDemoNumRiskFactors + kk];
		}

		if (sum <= kSstDemoCholeskyTolerance)
		{
			fprintf(stderr, "Error: Cholesky decomposition failed: Matrix is singular or not positive definite\n");

			return kCommonConstantReturnTypeError;
		}

		diagonal = sqrt(sum);
		cholesky[jj * kSstDemoNumRiskFactors + jj] = diagonal;

		for (size_t ii = jj + 1; ii < kSstDemoNumRiskFactors; ii++)
		{
			sum = kSstDemoMarketRiskCorrelation[ii][jj];

			for (size_t kk = 0; kk < jj; kk++)
			{
				sum -= cholesky[ii * kSstDemoNumRiskFactors + kk] * cholesky[jj * kSstDemoNumRiskFactors + kk];
			}

			cholesky[ii * kSstDemoNumRiskFactors + jj] = sum / diagonal;
		}
	}

	return kCommonConstantReturnTypeSuccess;
}

void
sampleMarketRiskNormals(
	const KernelParameters *    parameters,
	double *                    correlatedNormals)
{
	double  independentNormals[kSstDemoNumRiskFactors];
	double  sum;

	for (size_t ii = 0; ii < kSstDemoNumRiskFactors; ii++)
	{
		independentNormals[ii] = UxHwDoubleGaussDist(0.0, 1.0);
	}

	/*
	 *	Apply Cholesky: Z_correlated = L * Z_independent
	 */
	for (size_t ii = 0; ii < kSstDemoNumRiskFactors; ii++)
	{
		sum = 0.0;

		for (size_t jj = 0; jj <= ii; jj++)
		{
			sum += parameters->marketRiskCholeskyFactor[ii * kSstDemoNumRiskFactors + jj] * independentNormals[jj];
		}

		correlatedNormals[ii] = sum;
	}

	return;
}

double
calculateMarketRiskPnl(const double * correlatedNormals)
{
	double  deltaContribution   = 0.0;
	double  gammaContribution   = 0.0;
	double  factorChange;

	for (size_t ii = 0; ii < kSstDemoNumRiskFactors; ii++)
	{
		/*
		 *	Risk factor change: ΔX = σ · Z
		 */
		factorChange = kSstDemoVolatility[ii] * correlatedNormals[ii];

		/*
		 *	Delta contribution: δ · ΔX
		 */
		deltaContribution += kSstDemoDelta[ii] * factorChange;

		/*
		 *	Gamma contribution: (1/2) · γ · (ΔX)²
		 */
		gammaContribution += 0.5 * kSstDemoGamma[ii] * factorChange * factorChange;
	}

	return deltaContribution + gammaContribution;
}

double
calculateAggregatedLossFromNormals(
	double  z1,
	double  z2)
{
	const double    rho             = kSstDemoAggregationCorrelation;
	const double    insuranceNormal = rho * z1 + sqrt(1.0 - rho * rho) * z2;
	const double    insuranceLoss   = fmax(kSstDemoInsuranceRiskMean + kSstDemoInsuranceRiskStd * insuranceNormal, 0.0);

	return kSstDemoMarketRiskMean + kSstDemoMarketRiskStd * z1 + insuranceLoss;
}

double
drawLineOfBusinessLoss(size_t lineOfBusinessIndex)
{
	/*
	 *	`fmax` floors each value (each particle, on the Signaloid platform) at
	 *	zero, so the sub-zero probability mass folds onto zero.
	 */
	return fmax(
		UxHwDoubleGaussDist(kSstDemoLobMean[lineOfBusinessIndex], kSstDemoLobStd[lineOfBusinessIndex]),
		0.0
	);
}

double
calculateCapitalAllocationTotalLoss(const double * lineOfBusinessLosses)
{
	double totalLoss = 0.0;

	for (size_t ii = 0; ii < kSstDemoNumLinesOfBusiness; ii++)
	{
		totalLoss += lineOfBusinessLosses[ii];
	}

	return totalLoss;
}

double
calculateLsmcPrediction(
	double  x,
	double  epsilon)
{
	return kSstDemoLsmcIntercept + kSstDemoLsmcLinear * x + kSstDemoLsmcQuadratic * x * x + epsilon;
}

void
calculateOutputUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	double *                    outputVariables)
{
	calculateSelectedOutputsUxHw(parameters, outputSelect, outputVariables);

	return;
}

void
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples)
{
	sampleSelectedOutputMonteCarlo(
		parameters,
		outputSelect,
		numberOfMonteCarloIterations,
		outputVariables,
		monteCarloOutputSamples
	);

	return;
}
