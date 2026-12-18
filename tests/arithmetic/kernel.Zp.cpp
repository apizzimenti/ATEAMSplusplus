 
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
	std::uniform_int_distribution<int> intuniform(0, FIELD-1);

	// Construct a Complex (doesn't matter which).
	complexes::Cubical<Zp> C({3,3,3,3});
	Zp ZZ(FIELD);
	C.constructBoundaryMatrices(&ZZ);

	// Construct arithmetic resources.
	arithmetic::ComputeResources<Zp> resources;
	resources.arithmetize(&ZZ);
	resources.parallel->enabled = true;

	std::thread listener = resources.spinUp();

	// Include all the rows and perform the computation.
	std::vector<int> include(C.Coboundary.Matrices[2].nrow);
	std::iota(include.begin(), include.end(), 0);

	printvector<int>(include);

	SparseVector<Zp> sample = arithmetic::SubmatrixKernelSample<Zp>(
		C.Coboundary.Matrices[2],
		&ZZ,
		include,
		intuniform,
		RNG,
		resources
	);

	printvector<Zp>(sample);

	// Now, check whether we actually got something in the kernel and verify
	// that it's not entirely zero.
	if (!inKernel<Zp>(C.Coboundary.Matrices[2], sample, &ZZ)) RESULT = FAIL;

	resources.spinDown(&listener);

	cout << endl << endl << endl;
	
	return RESULT;
}
