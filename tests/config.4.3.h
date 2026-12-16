#pragma once
#include <array>

#ifndef ATEAMS_CONFIG
#define ATEAMS_CONFIG
#endif
#ifndef ATEAMS_COMPLEX
#define ATEAMS_COMPLEX
#endif
// Declare the top dimension and stochastic dimension of the Complex.
#define TopDimension 4
#define StochDimension 2

// Declare the total number of cells in the Complex.
#define TotalCells 1296
inline constexpr std::array<int,5> CellsByDimension = { 81, 324, 486, 324, 81 };
inline constexpr std::array<std::array<int,2>,5> BreaksByDimension = {{ { 0, 81 }, { 81, 405 }, { 405, 891 }, { 891, 1215 }, { 1215, 1296 }  }};
inline constexpr std::array<int,5> OffsetsByDimension = { 81, 405, 891, 1215, 1296 };
