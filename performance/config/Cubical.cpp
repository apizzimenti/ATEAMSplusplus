
#include <ATEAMS++/ATEAMS++.h>
#include <ATEAMS++/util.h>

using namespace ATEAMS;
using namespace std;

int main(int argc, char* argv[]) {
	// Get scale, dimension.
	int SCALE = stoi(argv[1]);
	int DIMENSION = stoi(argv[2]);
	int FIELD = stoi(argv[3]);

	// Construct a cubical complex of that size.
	vector<int> corners(DIMENSION, SCALE);
	Zp QQ(FIELD);

	arithmetic::FiniteArithmetic<Zp> A;
	A.arithmetize(&QQ);

	// Make all the matrices.
	complexes::Cubical<Zp> CUBICAL(corners);
	CUBICAL.constructBoundaryMatrices(&QQ);
	CUBICAL.constructFlatBoundaryMatrix();
	CUBICAL.constructFullBoundaryMatrix(&QQ);

	// Write config data to file.
	CUBICAL.toFile(
		std::format("./performance/precomputed/complexes/Cubical.{}.{}.h", DIMENSION, SCALE),
		DIMENSION,
		DIMENSION/2
	);

	// Write other config data to file.
	RingWriter<typename Zp::dtype>(
		std::format("./performance/precomputed/rings/Zp.{}.h", FIELD),
		FIELD == 2 ? "bool" : "unsigned long",
		QQ.characteristic,
		A.add,
		A.multiply,
		A.negate,
		A.invert
	);
}
