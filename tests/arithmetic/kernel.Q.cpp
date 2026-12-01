
#include <ATEAMS++/ATEAMS++.h>
#include "tests.h"

#include <random>
#include <SparseRREF/sparse_mat.h>

using namespace ATEAMS;
using namespace std;


int main(int argc, char *argv[]) {
	int FIELD = stoi(argv[1]);
	int RESULT = PASS;

	// Random device, uniform distribution.
	std::random_device rd;
	std::mt19937 RNG(rd());
	std::uniform_int_distribution<int> intuniform(0, FIELD);

	// Construct a Complex (doesn't matter which).
	complexes::Cubical<Q> C({3,3,3,3});
	Q QQ;
	C.constructBoundaryMatrices(&QQ);

	// Construct arithmetic resources.
	arithmetic::ComputeResources<Q> resources;
	std::thread listener = resources.spinUp();

	// Include all the rows and perform the computation.
	std::vector<int> include(C.Coboundary.Matrices[2].nrow);
	std::iota(include.begin(), include.end(), 0);

	SparseVector<Q> sample = arithmetic::SubmatrixKernelSample<Q>(
		C.Coboundary.Matrices[2],
		&QQ,
		exclude,
		intuniform,
		RNG,
		resources,
		false
	);

	// Now, check whether we actually got something in the kernel.
	if (!inKernel<Q>(C.Coboundary.Matrices[2], sample, &QQ)) RESULT = FAIL;

	resources.spinDown(&listener);
	
	return RESULT;
}
