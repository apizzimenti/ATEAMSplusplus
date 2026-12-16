#pragma once
#include <array>

#ifndef ATEAMS_CONFIG
#define ATEAMS_CONFIG
#endif
#ifndef ATEAMS_COMPLEX
#define ATEAMS_COMPLEX
#endif
// Declare the top dimension and stochastic dimension of the Complex.
#define TopDimension 3
#define StochDimension 1

// Declare the total number of cells in the Complex.
#define TotalCells 216
inline constexpr std::array<int,4> CellsByDimension = { 27, 81, 81, 27 };
inline constexpr std::array<std::array<int,2>,4> BreaksByDimension = {{ { 0, 27 }, { 27, 108 }, { 108, 189 }, { 189, 216 }  }};
inline constexpr std::array<int,4> OffsetsByDimension = { 27, 108, 189, 216 };
