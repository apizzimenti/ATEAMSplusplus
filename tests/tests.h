
#ifndef ATEAMS_TEST_H
#define ATEAMS_TEST_H

#include <ATEAMS++/ATEAMS++.h>
#include <SparseRREF/sparse_vec.h>
#include <vector>
#include <map>
#include <string>

// Typical data types.
typedef ATEAMS::FINITE FINITE;
typedef ATEAMS::RATIONAL RATIONAL;

// Dimensions over which we're testing.
constexpr std::vector<int> DIMENSIONS{2,3,4};

// Correct ranks of homology groups.
constexpr std::map<int,int> HOMOLOGICALRANK{
	{2, 2},
	{3, 3},
	{4, 6}
};

constexpr std::map<int,int> TOTALRANKBYDIMENSION {
	{2, 4},
	{3, 8},
	{4, 16}
};

// When to stop invading.
constexpr std::map<int,std::vector<int>> STOPINVADING{
	{2,{1}},
	{3,{1,2}},
	{4,{3,4}}
};

// Defines pass/fail, default number of iterations.
const int PASS = 0;
const int FAIL = 1;
const int ITERATIONS = 10;


















// ################################################################################
// ## ARITHMETIC TESTS ############################################################
// ################################################################################

ATEAMS::SparseVector<ATEAMS::Zp> randomizedVector(
	int N,
	std::uniform_int_distribution<int>& uniformValues,
	std::mt19937& RNG
) {
	std::vector<int> _random(N, 0);

	for (int t=0; t < N; t++) _random[t] = uniformValues(RNG);
	std::shuffle(_random.begin(), _random.end(), RNG);

	// Populate the SparseVector.
	ATEAMS::SparseVector<ATEAMS::Zp> random;
	
	for (int t=0; t < N; t++) {
		if (_random[t] > 0) {
			random.push_back((ATEAMS::INDEX)t, (typename ATEAMS::Zp::dtype)_random[t]);
		}
	}

	return random;
}

ATEAMS::SparseMatrix<ATEAMS::Zp> randomizedMatrix(
	int M,
	int N,
	std::uniform_int_distribution<int>& uniformValues,
	std::mt19937& RNG
) {
	ATEAMS::SparseMatrix<ATEAMS::Zp> A(M, N);

	for (int i=0; i < M; i++) {
		A.rows[i] = randomizedVector(N, uniformValues, RNG);
	}

	A.compress();

	return A;
}


// Checks whether a vector is in the kernel of a matrix.
template <typename RingLike>
inline bool inKernel(ATEAMS::SparseMatrix<RingLike> K, ATEAMS::SparseVector<RingLike> v, ATEAMS::Ring* R) {

	ATEAMS::SparseVector<RingLike> w = ATEAMS::arithmetic::SparseRightMultiplication<RingLike>(
		K, v, R
	);

	#ifndef NDEBUG
		SparseRREF::print_vec_info<ATEAMS::INDEX,typename RingLike::dtype>(v);
		SparseRREF::print_vec_info<ATEAMS::INDEX,typename RingLike::dtype>(w);
	#endif

	return w.size() < 1;
}












// ################################################################################
// ## PERSISTENCE TESTS ###########################################################
// ################################################################################


template <typename RingLike>
using RestrictedPersistenceAlgorithm = std::function<
		std::vector<int>
		(
			ATEAMS::complexes::Complex<RingLike>*,
			std::vector<int>&,
			ATEAMS::Ring*,
			int,
			ATEAMS::arithmetic::ComputeResources<RingLike>& resources
		)
	>;

template <typename RingLike>
using FullPersistenceAlgorithm = std::function<
		std::vector<int>
		(
			ATEAMS::complexes::Complex<RingLike>*,
			std::vector<int>&,
			ATEAMS::Ring*,
			ATEAMS::arithmetic::ComputeResources<RingLike>& resources
		)
	>;



template <typename RingLike>
inline bool checkRestrictedPersistence(
	ATEAMS::complexes::Complex<RingLike>* complex,
	int dimension,
	int expectedrank,
	ATEAMS::Ring* R,
	ATEAMS::arithmetic::ComputeResources<RingLike>& resources,
	std::mt19937& RNG,
	RestrictedPersistenceAlgorithm<RingLike> persistenceAlgorithm
) {
	// Initialize a filtration.
	std::vector<int> filtration(complex->size(), 0);
	std::iota(filtration.begin(), filtration.end(), 0);

	// Get the subset of things we want to shuffle.
	std::vector<int> subset(complex->Cells[dimension]);
	std::iota(subset.begin(), subset.end(), 0);

	// Shuffle them, and insert into the filtration.
	std::shuffle(subset.begin(), subset.end(), RNG);
	int offset = (dimension > 0) ? complex->Offsets[dimension-1] : 0;

	for (int t=complex->Offsets[dimension-1]; t < complex->Offsets[dimension]; t++) {
		filtration[t] = subset[t-offset]+offset;
	}

	// Check whether the rank is correct.
	std::vector<int> times = persistenceAlgorithm(complex, filtration, R, dimension, resources);
	return times.size() == expectedrank;
}


template <typename RingLike>
inline bool checkFullPersistence(
	ATEAMS::complexes::Complex<RingLike>* complex,
	int dimension,
	int expectedTotalRank,
	ATEAMS::Ring* R,
	ATEAMS::arithmetic::ComputeResources<RingLike>& resources,
	std::mt19937& RNG,
	FullPersistenceAlgorithm<RingLike> persistenceAlgorithm
) {
	// Initialize a filtration.
	std::vector<int> filtration(complex->size(), 0);
	std::iota(filtration.begin(), filtration.end(), 0);

	// Get the subset of things we want to shuffle.
	std::vector<int> subset(complex->Cells[dimension]);
	std::iota(subset.begin(), subset.end(), 0);

	// Shuffle them, and insert into the filtration.
	std::shuffle(subset.begin(), subset.end(), RNG);
	int offset = (dimension > 0) ? complex->Offsets[dimension-1] : 0;

	for (int t=complex->Offsets[dimension-1]; t < complex->Offsets[dimension]; t++) {
		filtration[t] = subset[t-offset]+offset;
	}

	// Check whether the rank is correct.
	std::vector<int> times = persistenceAlgorithm(complex, filtration, R, resources);
	return times.size() == expectedTotalRank;
}


template <typename RingLike>
inline bool checkSingleReindexing(
	ATEAMS::complexes::Complex<RingLike>* complex,
	int dimension,
	ATEAMS::arithmetic::ComputeResources<RingLike>& resources
) {
	ATEAMS::SparseMatrix<RingLike> Full = complex->Coboundary.Full;

	// Swap two elements and verify they are reindexed correctly.
	std::vector<int> filtration(complex->size(), 0);
	std::iota(filtration.begin(), filtration.end(), 0);

	int offset = 10;
	int firstIndex = complex->Breaks[dimension][0], secondIndex = complex->Breaks[dimension][0]+offset;

	ATEAMS::SparseVector<RingLike> first = Full[firstIndex];
	ATEAMS::SparseVector<RingLike> second = Full[secondIndex];

	// Find the first 3-dimensional cells with these indices in them.
	int firstFace, secondFace;
	bool foundfirst = false, foundsecond = false;

	for (int t=0; t < complex->size(); t++) {
		for (int i=0; i < Full[t].size(); i++) {
			if (Full[t](i) == firstIndex && !foundfirst) {
				firstFace = t;
				foundfirst = true;
			}

			if (Full[t](i) == secondIndex && !foundsecond) {
				secondFace = t;
				foundsecond = true;
			}

			if (foundfirst && foundsecond) break;
		}
	}

	// Swap, then reindex.
	filtration[firstIndex] = secondIndex;
	filtration[secondIndex] = firstIndex;
	ATEAMS::SparseMatrix<RingLike> FullReindexed = ATEAMS::topology::persistence::policies::reindexing::single<RingLike>(complex, filtration, resources, dimension);

	bool firstReindexed = false, secondReindexed = false;

	for (int i=0; i < Full[firstFace].size(); i++) {
		if (FullReindexed[firstFace](i) == secondIndex) firstReindexed = true;
		if (FullReindexed[secondFace](i) == firstIndex) secondReindexed = true;
	}

	bool SWAPPED = Full[firstIndex] == FullReindexed[secondIndex] && Full[secondIndex] == FullReindexed[firstIndex];

	return SWAPPED && firstReindexed && secondReindexed;
}


template <typename RingLike>
inline bool checkFullReindexing(
	ATEAMS::complexes::Complex<RingLike>* complex,
	ATEAMS::arithmetic::ComputeResources<RingLike>& resources
) {
	ATEAMS::SparseMatrix<RingLike> Full = complex->Coboundary.Full;

	// Swap two elements and verify they are reindexed correctly.
	std::vector<int> filtration(complex->size(), 0);
	std::iota(filtration.begin(), filtration.end(), 0);

	int dimension = 1;

	int offset = 10;
	int firstIndex = complex->Breaks[dimension][0], secondIndex = complex->Breaks[dimension][0]+offset;

	ATEAMS::SparseVector<RingLike> first = Full[firstIndex];
	ATEAMS::SparseVector<RingLike> second = Full[secondIndex];

	// Find the first 3-dimensional cells with these indices in them.
	int firstFace, secondFace;
	bool foundfirst = false, foundsecond = false;

	for (int t=0; t < complex->size(); t++) {
		for (int i=0; i < Full[t].size(); i++) {
			if (Full[t](i) == firstIndex && !foundfirst) {
				firstFace = t;
				foundfirst = true;
			}

			if (Full[t](i) == secondIndex && !foundsecond) {
				secondFace = t;
				foundsecond = true;
			}

			if (foundfirst && foundsecond) break;
		}
	}

	// Swap, then reindex.
	filtration[firstIndex] = secondIndex;
	filtration[secondIndex] = firstIndex;
	ATEAMS::SparseMatrix<RingLike> FullReindexed = ATEAMS::topology::persistence::policies::reindexing::single<RingLike>(complex, filtration, resources, dimension);

	bool firstReindexed = false, secondReindexed = false;

	for (int i=0; i < Full[firstFace].size(); i++) {
		if (FullReindexed[firstFace](i) == secondIndex) firstReindexed = true;
		if (FullReindexed[secondFace](i) == firstIndex) secondReindexed = true;
	}

	bool SWAPPED = Full[firstIndex] == FullReindexed[secondIndex] && Full[secondIndex] == FullReindexed[firstIndex];
	return SWAPPED && firstReindexed && secondReindexed;
}


template <typename RingLike>
inline int persistenceDispatcher(
	int argc,
	char *argv[],
	RestrictedPersistenceAlgorithm<RingLike> restrictedPersistenceAlgorithm,
	FullPersistenceAlgorithm<RingLike> fullPersistenceAlgorithm,
	bool parallel=true
) {
	int RESULT = PASS;
	int FIELD = std::stoi(argv[1]);
	RingLike R(FIELD);

	// Construct arithmetic resources.
	ATEAMS::arithmetic::ComputeResources<RingLike> resources;
	resources.arithmetize(&R);
	std::thread listener = resources.spinUp();

	// Create the RNG.
	std::random_device rd;
	std::mt19937 RNG(rd());
	
	for (auto [dimension, rank] : HOMOLOGICALRANK) {
		// Construct a Complex.
		ATEAMS::complexes::Cubical<RingLike> complex(&R, std::vector<int>(dimension, 3));

		// Construct boundary matrices.
		// complex.constructBoundaryMatrices(&R);
		// complex.constructFlatBoundaryMatrix();
		// complex.constructFullBoundaryMatrix(&R);
		
		// Make sure we've set the parallel computing resources correctly.
		resources.parallel->enabled = true;
		resources.parallel->build(complex.size(), complex.Cells.size());
		resources.serial->build(complex.size());

		// Check whether we're re-indexing properly.
		if (!checkSingleReindexing<RingLike>(&complex, dimension/2, resources)) {
			RESULT = FAIL;
			goto EXIT;
		}

		// Check whether we're persisting properly.
		for (int t=0; t < 64; t++) {
			if (!checkRestrictedPersistence<RingLike>(&complex, dimension/2, rank, &R, resources, RNG, restrictedPersistenceAlgorithm)) {
				RESULT = FAIL;
				goto EXIT;
			}

			if (!checkFullPersistence<RingLike>(&complex, dimension/2, TOTALRANKBYDIMENSION[dimension], &R, resources, RNG, fullPersistenceAlgorithm)) {
				RESULT = FAIL;
				goto EXIT;
			}
		}
	}

	EXIT:
		resources.spinDown(&listener);
		return RESULT;
}









// ################################################################################
// ## MODEL TESTS #################################################################
// ################################################################################

template <typename RingLike>
bool allEntriesIn(int low, int high, ATEAMS::SparseVector<RingLike>& x) {
	for (int i=0; i < x.size(); i++) {
		if ((int)x[i] < low || high <= (int)x[i]) return false;
	}

	return true;
}


#endif
