
#include <ATEAMS++/ATEAMS++.h>
#include "tests.h"

using namespace ATEAMS;
using namespace std;


int main(int argc, char* argv[]) {
	// Field.
	int q = stoi(argv[1]);
	int M = stoi(argv[2]);
	int N = stoi(argv[3]);
	int TRIALS = stoi(argv[4]);
	int RESULT = PASS;

	Zp R(q);

	// RNGs and stuff.
	random_device rd;
	mt19937 RNG(rd());

	uniform_int_distribution<int> uniformValues(0, R.characteristic-1);

	// Construct arithmetic resources.
	ATEAMS::arithmetic::ComputeResources<Zp> resources;
	resources.arithmetize(&R);
	resources.parallel->enabled = true;
	
	std::thread listener = resources.spinUp();

	for (int t=0; t < TRIALS; t++) {
		// Create random vectors of the same length.
		SparseVector<Zp> u = randomizedVector(N, uniformValues, RNG);
		SparseVector<Zp> v = randomizedVector(N, uniformValues, RNG);

		SparseVector<Zp> tu(u);
		SparseVector<Zp> tv(v);

		typename Zp::dtype def = arithmetic::SparseVectorDot<Zp>(tu, tv, &R);
		typename Zp::dtype res = arithmetic::SparseVectorDot<Zp>(u, v, &R, resources);

		if (def != res) {
			RESULT = FAIL;
			print_vec_info<INDEX,typename Zp::dtype>(u);
			cerr << endl;
			print_vec_info<INDEX,typename Zp::dtype>(v);
			cerr << std::format("{} != {}", (int)def, (int)res);
			cerr << endl;
			break;
		}
	}

	resources.spinDown(&listener);

	return RESULT;
}
