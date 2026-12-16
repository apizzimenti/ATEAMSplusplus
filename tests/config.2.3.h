#pragma once
#include <array>

#ifndef ATEAMS_CONFIG
#define ATEAMS_CONFIG
#endif
#ifndef ATEAMS_COMPLEX
#define ATEAMS_COMPLEX
#endif
// Declare the top dimension and stochastic dimension of the Complex.
#define TopDimension 2
#define StochDimension 1

// Declare the total number of cells in the Complex.
#define TotalCells 36
inline constexpr std::array<int,3> CellsByDimension = { 9, 18, 9 };
inline constexpr std::array<std::array<int,2>,3> BreaksByDimension = {{ { 0, 9 }, { 9, 27 }, { 27, 36 }  }};
inline constexpr std::array<int,3> OffsetsByDimension = { 9, 27, 36 };
