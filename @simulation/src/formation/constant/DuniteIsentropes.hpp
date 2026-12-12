#pragma once

#include "formation/schema/DuniteSample.hpp"

#include <array>

namespace derivean::simulation::formation {

// Nakajima et al. (2021), MeltScalingLaw 2eca30f2, rho_u_S1100.dat and
// rho_u_S3160.dat through the first knot beyond the terrestrial mantle.
// Use each table only on its own isentrope. See docs/credits.md.
inline constexpr double coldMantleEntropyJoulesPerKilogramKelvin = 1100.0;
inline constexpr double hotMantleEntropyJoulesPerKilogramKelvin = 3160.0;
inline constexpr std::array coldDunite{
    DuniteSample{3.23682453e+03, 1.00000000e+00, 8.76132769e+04},
    DuniteSample{3.62524347e+03, 1.31220291e+01, 2.29482162e+05},
    DuniteSample{3.96235627e+03, 2.87172561e+01, 7.46826405e+05},
    DuniteSample{4.06027269e+03, 3.32487913e+01, 8.97667298e+05},
    DuniteSample{4.54750541e+03, 5.98667028e+01, 2.10110409e+06},
    DuniteSample{5.09320606e+03, 8.87445525e+01, 3.72917260e+06},
    DuniteSample{5.27391420e+03, 1.17866504e+02, 4.55443306e+06},
    DuniteSample{5.70439078e+03, 1.87247983e+02, 6.52212163e+06},
};
inline constexpr std::array hotDunite{
    DuniteSample{3.23682453e+03, 1.00000000e+00, 1.18678276e+06},
    DuniteSample{3.40133906e+03, 6.39644694e+00, 1.28379721e+06},
    DuniteSample{3.62524347e+03, 1.62375467e+01, 1.42772304e+06},
    DuniteSample{4.06027269e+03, 3.67222608e+01, 2.19369827e+06},
    DuniteSample{4.46282260e+03, 5.90631116e+01, 3.26153505e+06},
    DuniteSample{4.54750541e+03, 6.37752145e+01, 3.48984659e+06},
    DuniteSample{5.09320606e+03, 9.32287011e+01, 5.22213670e+06},
    DuniteSample{5.70439078e+03, 1.92422200e+02, 8.11328909e+06},
};

} // namespace derivean::simulation::formation

// MIT License
//
// Copyright (c) 2020 Miki Nakajima
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.
