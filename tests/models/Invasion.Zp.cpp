
#include <ATEAMS++/ATEAMS++.h>
#include "tests.h"

using namespace ATEAMS;
using namespace std;


using Model = models::Invasion<Zp>;
using Parameters = models::ModelParameters;

using Structure = complexes::Cubical<Model::RingType>;
using State = Model::State;
using Chain = statistics::Chain<Model>;

int main(int argc, char *argv[]) {
	int FIELD = stoi(argv[1]);
	int RESULT = PASS;

	Model::RingType RR(FIELD);

	for (int dimension : DIMENSIONS) {
		vector<int> corners(dimension, 3);
		Structure CUBICAL(&RR, corners);


		Parameters PARAMETERS;
		PARAMETERS.coefficients = &RR;
		PARAMETERS.dimension = dimension/2;
		PARAMETERS.stoppingFunction = statistics::stopInvadingAt(STOPINVADING[dimension]);

		Model MODEL(&COMPLEX, PARAMETERS);
		Chain CHAIN(&MODEL, ITERATIONS);

		vector<int> RANKS;
		int low = 0, high = COMPLEX.Cells[PARAMETERS.dimension];

		for (State STATE : CHAIN.simulate()) {
			// Check that we have an appropriate number of giant cycles.
			if (STATE.rank > HOMOLOGICALRANK[dimension]) RESULT = FAIL;
			RANKS.push_back(STATE.rank);

			// Check that all the included values are between 0 and the number
			// of d-cells.
			for (auto& t : STATE.includes) {
				if (!(low <= t && t <= high)) RESULT = FAIL;
			}
		}

		// In the even dimensions, check whether all the ranks were the same;
		// if so, there's something weird going on.
		if (!dimension%2 && std::equal(RANKS.begin()+1, RANKS.end(), RANKS.begin())) RESULT = FAIL;
	}

	return RESULT;
}

