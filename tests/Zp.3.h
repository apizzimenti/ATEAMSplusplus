#pragma once
#include <array>

#ifndef ATEAMS_CONFIG
#define ATEAMS_CONFIG
#endif
#ifndef ATEAMS_ARITHMETIC
#define ATEAMS_ARITHMETIC
#endif

inline constexpr int ATEAMS_FINITE_MODULUS = 3;

inline constexpr std::array<std::array<unsigned long,3>,3> ATEAMS_FINITE_ADDITION = {{ { 0, 1, 2 }, { 1, 2, 0 }, { 2, 0, 1 }  }};

inline constexpr std::array<std::array<unsigned long,3>,3> ATEAMS_FINITE_MULTIPLICATION = {{ { 0, 0, 0 }, { 0, 1, 2 }, { 0, 2, 1 }  }};

inline constexpr std::array<unsigned long,3> ATEAMS_FINITE_NEGATION = { 0, 2, 1 };

inline constexpr std::array<unsigned long,3> ATEAMS_FINITE_INVERSION = { 0, 1, 2 };

