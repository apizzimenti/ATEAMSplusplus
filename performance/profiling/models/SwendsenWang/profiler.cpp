
#ifndef _SPARSERREF_PRECOMP_MATH
	#define _SPARSERREF_PRECOMP_MATH
	#include <array>
	
	static inline constexpr std::array<std::array<unsigned long,3>,3> _ADDITION = {{ { 0, 1, 2 }, { 1, 2, 0 }, { 2, 0, 1 }  }};
	static inline constexpr std::array<std::array<unsigned long,3>,3> _MULTIPLICATION = {{ { 0, 0, 0 }, { 0, 1, 2 }, { 0, 2, 1 }  }};
	static inline constexpr std::array<unsigned long,3> _NEGATION = { 0, 2, 1 };
	static inline constexpr std::array<unsigned long,3> _INVERSION = { 0, 1, 2 };

#endif

#include "precomputed/complexes/Cubical.4.16.h"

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
	// auto start = chrono::high_resolution_clock::now();
	auto start = chrono::steady_clock::now();

	for (State STATE : CHAIN.simulate()) {
		energy[t] = STATE.energy;
		occupied[t] = STATE.occupied;
		satisfied[t] = STATE.satisfied;
		t++;

		// Fake a progress bar.
		cout << estimatedTTC(start, t, TRIALS);
	}
	cout << endl;

	auto end = chrono::steady_clock::now();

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