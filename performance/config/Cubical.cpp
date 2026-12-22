
#include <ATEAMS++/ATEAMS++.h>

using namespace ATEAMS;
using namespace std;

int main(int argc, char* argv[]) {
	// Get scale, dimension.
	int SCALE = stoi(argv[1]);
	int DIMENSION = stoi(argv[2]);

	// Construct a cubical complex of that size.
	vector<int> corners(DIMENSION, SCALE);
	Zp QQ(3);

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
}
