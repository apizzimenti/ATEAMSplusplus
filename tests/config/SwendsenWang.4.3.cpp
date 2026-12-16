

#ifndef _SPARSERREF_PRECOMP_MATH
	#define _SPARSERREF_PRECOMP_MATH
	#include <array>
	
	static inline constexpr std::array<std::array<unsigned long,3>,3> _ADDITION = {{ { 0, 1, 2 }, { 1, 2, 0 }, { 2, 0, 1 }  }};
	static inline constexpr std::array<std::array<unsigned long,3>,3> _MULTIPLICATION = {{ { 0, 0, 0 }, { 0, 1, 2 }, { 0, 2, 1 }  }};
	static inline constexpr std::array<unsigned long,3> _NEGATION = { 0, 2, 1 };
	static inline constexpr std::array<unsigned long,3> _INVERSION = { 0, 1, 2 };

#endif

#include "config.4.3.h"
#include "tests.h"


using namespace ATEAMS;
using namespace std;


using Model = models::SwendsenWang<Zp>;
using Parameters = models::ModelParameters;

using Structure = complexes::Cubical<Model::RingType>;
using State = Model::State;
using Chain = statistics::Chain<Model>;


int main(int argc, char *argv[]) {
	int FIELD = stoi(argv[1]);
	int RESULT = PASS;
	int dimension = 4;

	vector<int> corners(dimension, 3);
	Structure CUBICAL(corners);

	Model::RingType RR(FIELD);

	Parameters PARAMETERS;
	PARAMETERS.coefficients = &RR;
	PARAMETERS.dimension = dimension/2;
	PARAMETERS.temperatureFunction = statistics::selfdual(&RR);

	Model MODEL(&CUBICAL, PARAMETERS);
	Chain CHAIN(&MODEL, ITERATIONS);

	for (State STATE : CHAIN.simulate()) {
		// Figure out which cells were excluded; on these cells, the cochain
		// can evaluate to anything. We just want the ones that evaluate to
		// 0.
		vector<int> unsatisfied = statistics::unsatisfied<Zp>(
			&CUBICAL, STATE.cochain, MODEL.coefficients, PARAMETERS.dimension
		);

		SparseMatrix<Zp> REDUCED = MODEL.complex->Coboundary.Matrices[PARAMETERS.dimension];
		for (auto u : unsatisfied) REDUCED[u].zero();
		REDUCED.clear_zero_row();
		REDUCED.compress();

		// Verify that the sampled cochain is in the kernel of the reduced
		// coboundary matrix.
		if (!inKernel<Model::RingType>(REDUCED, STATE.cochain, MODEL.coefficients)) RESULT = FAIL;

		// Verify that the cochain maps to the right ring.
		if (!allEntriesIn<Model::RingType>(0, RR.characteristic, STATE.cochain)) RESULT = FAIL;
	}

	return RESULT;
}

