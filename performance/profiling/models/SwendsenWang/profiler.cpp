
#include "precomputed/complexes/Cubical.4.16.h"

// Define a task:thread ratio for SparseRREF reduction. Setting this to (e.g.)
// 16 means that SparseRREF will only run in parallel if there are more than
// 16 tasks (e.g. rows to eliminate) per available thread and, if it executes
// the code in parallel, will chunk tasks into blocks of size 16.
#define TASK_THREAD_RATIO 256

#include <ATEAMS++/ATEAMS++.h>
#include "metadata.h"

using namespace ATEAMS;
using namespace std;

using Model = models::SwendsenWang<Zp>;
using Parameters = models::ModelParameters;

using Cubical = complexes::Cubical<Model::RingType>;
using Chain = statistics::Chain<Model>;
using State = Chain::State;


int main(int argc, char* argv[]) {
	string HOST = argv[1];
	int SCALE = std::stoi(argv[2]);
	int DIMENSION = std::stoi(argv[3]);
	int FIELD = std::stoi(argv[4]);
	int TRIALS = std::stoi(argv[5]);
	string TIMESTAMP = (string)argv[6];
	string OUT = (string)argv[7];

	// Prep metadata.
	METADATA META;
	META.TIMESTAMP = TIMESTAMP;
	
	// Construct a cubical complex.
	vector<int> corners(DIMENSION, SCALE);
	Cubical COMPLEX(corners);

	Model::RingType RR(FIELD);

	// Parametrize + initialize the model.
	Parameters PARAMETERS;
	PARAMETERS.coefficients = &RR;
	PARAMETERS.temperatureFunction = statistics::selfdual(&RR);
	PARAMETERS.dimension = DIMENSION/2;

	Model MODEL(&COMPLEX, PARAMETERS);
	Chain CHAIN(&MODEL, TRIALS);

	// Data storage.
	vector<int> energy(TRIALS);
	vector<int> occupied(TRIALS);
	vector<int> satisfied(TRIALS);

	int t=0;
	auto start = chrono::high_resolution_clock::now();

	for (State STATE : CHAIN.simulate()) {
		energy[t] = STATE.energy;
		occupied[t] = STATE.occupied;
		satisfied[t] = STATE.satisfied;
		t++;

		// Fake a progress bar.
		cout << estimatedTTC(start, t, TRIALS);
	}
	cout << endl;

	auto end = chrono::high_resolution_clock::now();

	// Add the parameters we care about to the metadata.
	META.MODEL = MODEL.name;
	META.PARAMETERS["FIELD"] = PARAMETERS.coefficients->characteristic;
	META.PARAMETERS["TOPDIMENSION"] = DIMENSION;
	META.PARAMETERS["PLAQUETTEDIMENSION"] = DIMENSION/2;
	META.PARAMETERS["SCALE"] = SCALE;
	META.PARAMETERS["ITERATIONS"] = TRIALS;
	META.PARAMETERS["TEMPERATURE"] = PARAMETERS.temperatureFunction(0);

	// Localize the time; compute the time-to-completion; write to file.
	META.ttc(start, end);
	META.write(OUT);

	return 0;
}