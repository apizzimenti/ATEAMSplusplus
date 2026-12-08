
#ifndef ATEAMS_COMPLEXES_COMPLEX_H
#define ATEAMS_COMPLEXES_COMPLEX_H

#include "ATEAMS++/common.h"

#include <vector>
#include <string>
#include <fstream>
#include <iostream>



namespace ATEAMS::complexes {
	/** @cond */
	typedef uint16_t bitstring;
	typedef std::vector<std::vector<std::vector<bitstring>>> HammingCube;
	typedef std::vector<std::vector<std::vector<int>>> HammingCubeBoundary;
	typedef HammingCubeBoundary Lattice;
	typedef std::map<std::vector<int>,int> indexer;

	// struct indexer {
	// 	std::vector<std::vector<int>> points;
	// 	std::vector<int> indices;

	// 	constexpr int operator[](std::vector<int> point) {
	// 		auto it = std::find(points.begin(), points.end(), point);

	// 		if (it != points.end()) {
	// 			int index = std::distance(points.begin(), it);
	// 			return indices[index];
	// 		}

	// 		return -1;
	// 	}

	// 	constexpr void try_emplace(std::vector<int> point, int index) {
	// 		if (!std::ranges::contains(points, point)) {
	// 			points.push_back(point);
	// 			indices.push_back(index);
	// 		}
	// 	}

	// 	constexpr int size() { return points.size(); };
	// };

	/** @endcond */

	/**
	 * @struct BoundaryData
	 * @brief Encodes a complex by its boundary matrices.
	 * 
	 * @tparam RingLike A @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @var BoundaryData::Matrices
	 * 	@ref SparseMatrices where `Matrices[d]` is the \f$d\f$th boundary
	 * 	matrix \f$\partial_d\f$ of the given complex.
	 * 
	 * @var BoundaryData::Bases
	 * 	@ref SparseBases where `Bases[d]` is a @ref SparseBasis representing
	 * 	a basis for the \f$d\f$th homology group \f$H_d(X)\f$.
	 * 
	 * @var BoundaryData::Full
	 * 	A @ref SparseMatrix representing the full boundary matrix \f$\partial\f$
	 * 	for the complex \f$X\f$ --- that is, the square matrix with rows and
	 * 	columns indexed by all cells of \f$X\f$ where \f$\partial_{ij} = \pm 1\f$
	 * 	if cell \f$i\f$ is a face of cell \f$j\f$, and \f$0\f$ otherwise.
	 * 
	 * @var BoundaryData::Flat
	 * 	A vector of vectors representing the fully indexed flat boundary
	 * 	matrix. For example, the \f$d\f$th entry contains the indices of its
	 * 	\f$(d-1)\f$-dimensional faces.
	 */
	template <typename RingLike>
	struct BoundaryData {
		SparseMatrices<RingLike> Matrices;
		SparseBases<RingLike> Bases;
		SparseMatrix<RingLike> Full;
		FlatBoundaryMatrix Flat;
	};

	/**
	 * @class Complex
	 * @brief Template class for various complexes.
	 * @tparam RingLike A @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @var Complex::Boundary
	 * 	@brief Boundary data.
	 * 
	 * @var Complex::Coboundary
	 * 	@brief Coboundary data.
	 * 
	 * @var Complex::Cells
	 * 	@brief Cell counts; `Cells[d]` is the number of \f$d\f$-dimensional cells
	 * 	in the complex.
	 * 
	 * @var Complex::Breaks
	 * 	@brief The \f$d\f$th entry indicates the starting and ending
	 *  indices of \f$d\f$-cells in the full/flat boundary matrices.
	 * 
	 * @var Complex::Offsets
	 * 	@brief The \f$d\f$th entry indicates the cumulative number of
	 *  cells over all dimensions lower than d.
	 * 
	 * @var Complex::_size
	 * 	@brief Number of cells in the complex.
	 * 
	 * @var Complex::periodic
	 * 	@brief Does this complex have periodic boundary conditions?
	 */
	template <typename RingLike>
	class Complex {
		public:
			const Ring* coefficients;

			const BoundaryData<RingLike> Boundary;
			const BoundaryData<RingLike> Coboundary;
			
			const std::vector<int> Cells;
			const std::vector<std::vector<int>> Breaks;
			const std::vector<int> Offsets;

			const int _size;
			const int dimension;

			bool periodic;

			/**
			 * @brief Exposed coefficient ring type. See @ref Ring.
			 */
			using RingType = RingLike;


			// constexpr Complex(
			// )

			constexpr Complex(
				Ring* R,
				const int& dimension,
				bool periodic,
				std::vector<int> Cells,
				std::vector<std::vector<int>> Breaks,
				std::vector<int> Offsets,
				int _size,
				BoundaryData<RingLike> Boundary,
				BoundaryData<RingLike> Coboundary
			) : 
				coefficients(R),
				dimension(dimension),
				periodic(periodic),
				Cells(Cells),
				Breaks(Breaks),
				Offsets(Offsets),
				_size(_size),
				Boundary(Boundary),
				Coboundary(Coboundary)
			{ };

			constexpr Complex(
				Ring* R,
				const int& dimension,
				bool periodic,
				const std::vector<int>& Cells
			) : 
				coefficients(R),
				dimension(dimension),
				periodic(periodic),
				Cells(Cells) 
			{ };

			constexpr Complex(
				Ring* R,
				const int& dimension,
				bool periodic
			) : 
				coefficients(R),
				dimension(dimension),
				periodic(periodic)
			{ };

			constexpr Complex(
				Ring* R,
				int dimension
			) : 
				coefficients(R),
				dimension(dimension),
				periodic(true)	
			{ };

			/**
			 * @brief Writes the full boundary matrix (and some auxiliary data)
			 * 	to file.
			 * @param filename Destination.
			 */
			void toFile(const std::string& filename) {
				// Write to a matrix market (.mtx) file.
				std::ofstream out(filename);

				if (out.is_open()) {
					// First, write the total number of cells in the complex.
					out << std::format("{}\n", this->size());

					// Next, write the index breaks (so we can separate the full
					// boundary matrix into individual boundary matrices).
					for (auto &b : this->Breaks) out << b[0] << " ";
					out << "\n";

					// Next, write the dimensions of the full matrix.
					out << std::format("{} {}\n", this->Boundary.Full.nrow, this->Boundary.Full.ncol);

					// Next, write the actual matrix values.
					for (int r=0; r < this->Boundary.Full.nrow; r++) {
						const SparseVector<RingLike>& row = this->Boundary.Full.rows[r];

						for (size_t i=0; i < row.size(); i++) {
							out << std::format("{} {}\n", row(i), row[i]);
						}
					}
				}

				out.close();
			}

			/**
			 * @brief Reads boundary matrices from file.
			 * @param filename Source.
			 */
			void fromFile(const std::string& filename);

			/** @brief Total number of cells. */
			int size() const { return _size; };
	};
}

#endif
