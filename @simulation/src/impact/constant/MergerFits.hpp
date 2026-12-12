#pragma once

#include <array>

namespace derivean::simulation::impact {

// Nakajima et al. (2021), corrected MeltScalingLaw data at 2eca30f2.
// parameter.txt, first row (merger at mutual escape speed). See docs/credits.md.
inline constexpr std::array mantlePartition{0.801207441399, 0.0727230074269, -0.115208790107};
inline constexpr std::array internalEnergyConversion{0.345777121939,   0.395286952012,  0.269874242841,  0.011646129116,
                                                     -0.0694049835625, 0.0453660023186, -0.0165998191537};

// coef.txt rows for 30, 45 and 60 degrees. Each row groups degrees 0, 1, 2
// of the angular expansion for each radial power from -2 through +2.
using RadialFit = std::array<std::array<double, 3>, 5>;
inline constexpr std::array<RadialFit, 3> heatingProfiles{{
    {{
        {40.49826, -16.74219, -23.85757},
        {-251.3606, 89.04029, 131.21522},
        {577.78723, -174.32991, -268.57674},
        {-581.33742, 149.48022, 243.89977},
        {217.05037, -46.86516, -82.82947},
    }},
    {{
        {65.01283, -18.13025, -21.1541},
        {-395.85469, 97.42346, 112.39914},
        {893.38938, -192.99787, -220.05793},
        {-884.66912, 166.91905, 189.00377},
        {325.16845, -52.81805, -59.9777},
    }},
    {{
        {54.66368, 11.67449, 19.63294},
        {-338.71364, -78.37981, -122.8598},
        {775.80947, 192.46093, 283.2857},
        {-778.17344, -205.36017, -285.31405},
        {289.40211, 80.90469, 106.44383},
    }},
}};

} // namespace derivean::simulation::impact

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
