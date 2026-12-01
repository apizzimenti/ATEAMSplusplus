
#ifndef ATEAMS_MODELS_INVADEDCLUSTER_T
#define ATEAMS_MODELS_INVADEDCLUSTER_T

#ifndef ATEAMS_MODELS_INVADEDCLUSTER_H
#error __FILE__ should only be included from models/InvadedCluster.h.
#endif

#include "ATEAMS++/util.h"
#include "ATEAMS++/common.h"
#include "ATEAMS++/models/InvadedCluster.h"
#include "ATEAMS++/arithmetic/kernel.h"
#include "ATEAMS++/topology/persistence.h"

#include <SparseRREF/sparse_vec.h>

#include <random>
#include <algorithm>
#include <cassert>


namespace ATEAMS {
	namespace models {

		template <typename RingLike>
		InvadedCluster<RingLike>::State InvadedCluster<RingLike>::sample(
			int t,
			InvadedCluster<RingLike>::State& state,
			arithmetic::ComputeResources<RingLike>& resources
		) {
			int d = this->dimension,
				N = this->complex->Cells[d];

			// Find the d-cells on which the cochain does *not* vanish; these
			// are the cells to (by default) exclude.
			std::vector<int>& exclude = this->exclude,
				include = this->include;
			
			arithmetic::NonzeroIndices<RingLike>(
				this->complex->Coboundary.Matrices[d],
				state.cochain,
				exclude,
				this->coefficients,
				resources
			);

			// Find the d-cells to *in*clude, and shuffle them.
			arithmetic::helpers::diff(this->referenceIndices, exclude, include);
			std::shuffle(include.begin(), include.end(), this->RNG);

			// If we're debugging, verify that the cells corresponding to indices
			// reported here are actually not sent to 0.
			if (this->DEBUG) {
				for (auto& e : exclude) {
					typename RingLike::dtype r = arithmetic::SparseVectorDot<RingLike>(
						this->complex->Coboundary.Matrices[d][e],
						state.cochain,
						this->coefficients
					);
					assert(r > 0);
				}
			}

			// Construct the filtration.
			std::vector<int>& subfiltration = this->subfiltration;

			#pragma omp parallel for default(shared) if(resources.parallel->enabled && N > resources.parallel->threshold)
			for (int i=0; i < N; i++) {
				if (i < include.size()) subfiltration[i] = include[i];
				else subfiltration[i] = exclude[i-include.size()];
			}

			int stop = this->complex->Breaks[d][1],
				start = this->complex->Breaks[d][0];
			
			// Fill in all the indices for cells of dimension not equal to d.
			// TODO a small optimization: we only have to do the persistence algorithm
			// through the (d+1)-dimensional cells to capture the d-dimensional events.
			// This will probably save a boatload of time!
			#pragma omp parallel for default(shared) if(resources.parallel->enabled && N > resources.parallel->threshold)
			for (int j=0; j < N; j++) this->filtration[j+start] = subfiltration[j]+start;

			// Persist.
			std::vector<int> essential = topology::persistence::persistence<RingLike>(
				this->complex,
				this->filtration,
				this->coefficients,
				this->dimension,
				resources
			);

			if (this->DEBUG) {
				cerr << "filtration:" << endl;
				printvector<int>(this->filtration);
				cerr << endl;

				cerr << std::format("essential cycles (of dimension) {}", d) << endl;
				printvector<int>(essential);
				cerr << endl;
			}

			// Now, sample from the kernel of the coboundary matrix corresponding
			// to the included cells at or before the stopping point.
			int cycleAppearsAt = essential[this->stoppingFunction(state.t)]-start;

			// If the desired giant cycle appears *after* all the satisfied cells
			// are included --- that is, the topological stopping condition is
			// not satisfied ---- then sample a new cochain that is a cocycle
			// on the included cells.
			std::vector<int>& includedRows = this->includedRows;
			includedRows.insert(includedRows.begin(), include.begin(), include.begin()+cycleAppearsAt);
			includedRows.resize(std::min((int)include.size(), cycleAppearsAt));

			SparseVector<RingLike> sample = arithmetic::SubmatrixKernelSample<RingLike>(
				this->complex->Coboundary.Matrices[d],	// complete dth coboundary matrix
				this->coefficients,						// field
				includedRows,							// rows to include
				this->intuniform,						// uniform random over field
				this->RNG,								// RNG
				resources,								// compute resources
				this->DEBUG								// debugging
			);

			// If we're debugging, check whether we actually sampled from the kernel.
			if (this->DEBUG) {
				// Copy and pare down the coboundary matrix.
				int m = this->complex->Coboundary.Matrices[d].nrow,
					n = this->complex->Coboundary.Matrices[d].ncol;

				SparseMatrix<RingLike> subcbd(m,n);
				for (int& i : includedRows) subcbd[i] = this->complex->Coboundary.Matrices[d][i];

				// Multiply, and check whether there's anything in the resulting std::vector;
				// there shouldn't be (i.e. it should have size 0).
				SparseVector<RingLike> outcome = arithmetic::SparseRightMultiplication<RingLike>(
					subcbd,
					sample,
					this->coefficients
				);
				assert(outcome.size() < 1);
			}

			// Adjust indices for essential cycles.
			std::for_each(essential.begin(), essential.end(), [start](int &k) { k -= start; });
			std::erase_if(essential, [&includedRows](int &k) { return k > includedRows.size(); });

			// Reassign the cochain.
			state.cochain.reserve(sample.size(), false);
			state.cochain.resize(sample.size());

			#pragma omp parallel for default(shared) if(resources.parallel->enabled && sample.size() > 1e4)
			for (int i=0; i<sample.size(); i++) {
				state.cochain(i) = sample(i);
				state.cochain[i] = sample[i];
			}

			// Assign remaining variables.
			state.essential = essential;
			state.rank = essential.size();
			state.satisfied = include.size();	// TODO satisfied of the previous cochain
			state.occupied = includedRows.size();
			state.energy = -exclude.size();		// TODO energy of the previous cochain
			state.t = t;

			return state;
		}


		template <typename RingLike>
		InvadedCluster<RingLike>::State InvadedCluster<RingLike>::initialize(
			InvadedCluster<RingLike>::State& state
		) {
			size_t dimension = this->dimension-1;
			int N = this->complex->Cells[dimension];

			SparseVector<RingLike> cochain;
			for (int i=0; i < N; i++) cochain.push_back(
				(INDEX)i, (typename RingLike::dtype)this->intuniform(this->RNG)
			);

			cochain.compress();
			state.cochain = cochain;
			return state;
		}


		template <typename RingLike>
		InvadedCluster<RingLike>::State InvadedCluster<RingLike>::initialize(
			SparseVector<RingLike> c,
			InvadedCluster<RingLike>::State& state
		) {
			state.cochain = c;
			return state;
		}


		template <typename RingLike>
		InvadedCluster<RingLike>::InvadedCluster(
			complexes::Complex<RingLike>* complex,
			ModelParameters parameters
		) : InvadedCluster<RingLike> (
			complex,
			parameters.coefficients,
			parameters.dimension,
			parameters.stoppingFunction,
			parameters.DEBUG
		) { };

		template <typename RingLike>
		InvadedCluster<RingLike>::InvadedCluster(
			complexes::Complex<RingLike>* complex,
			Ring* R,
			int dimension,
			std::function<int(int)> stoppingFunction,
			bool DEBUG
		) : Model<RingLike,SparseVector>(R, dimension, DEBUG) {
			this->complex = complex;
			this->stoppingFunction = stoppingFunction;

			// Determine the field and build the boundary matrices for the Complex.
			this->complex->constructBoundaryMatrices(this->coefficients);

			// If the characteristic of the field is 0 (i.e. we're over the
			// rationals), then compute persistence over Z/3Z.
			if (this->coefficients->characteristic == 0) {
				Zp RR(3);
				this->coefficients = &RR;
			}

			// If the characteristic of the field is greater than 2 (i.e. we're
			// spoofing the rationals or are not in Z/2Z)...
			if (this->coefficients->characteristic > 2) {
				this->intuniform = std::uniform_int_distribution<int>(0, this->coefficients->characteristic-1);
				this->complex->constructFullBoundaryMatrix(this->coefficients);
			} else {
				this->intuniform = std::uniform_int_distribution<int>(0, 1);
				this->complex->constructFlatBoundaryMatrix();
			}
			
			std::vector<int> filtration(this->complex->size());
			std::iota(filtration.begin(), filtration.end(), 0);
			this->filtration = filtration;

			this->subfiltration = std::vector<int>(this->complex->Cells[this->dimension]);

			// Default set of indices to compare against.
			std::vector<int> reference(this->complex->Cells[this->dimension]);
			std::iota(reference.begin(), reference.end(), 0);
			this->referenceIndices = reference;

			this->include = std::vector<int>();
			this->exclude = std::vector<int>();
			this->includedRows = std::vector<int>();

			// Initialize a random number generator.
			std::random_device rd;
			this->RNG = std::mt19937(rd());
		};
	}
}

#endif
