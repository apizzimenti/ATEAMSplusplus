#pragma once
#include <array>

#ifndef ATEAMS_CONFIG
#define ATEAMS_CONFIG
#endif
#ifndef ATEAMS_ARITHMETIC
#define ATEAMS_ARITHMETIC
#endif
inline constexpr int ATEAMS_FINITE_MODULUS = 2;

inline constexpr std::array<std::array<bool,2>,2> ATEAMS_FINITE_ADDITION = {{ { 0, 1 }, { 1, 0 }  }};

inline constexpr std::array<std::array<bool,2>,2> ATEAMS_FINITE_MULTIPLICATION = {{ { 0, 0 }, { 0, 1 }  }};

inline constexpr std::array<bool,2> ATEAMS_FINITE_NEGATION = { 0, 1 };

inline constexpr std::array<bool,2> ATEAMS_FINITE_INVERSION = { 1, 1 };

