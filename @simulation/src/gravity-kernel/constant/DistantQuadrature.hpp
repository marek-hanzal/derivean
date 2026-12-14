#pragma once

#include "gravity-kernel/schema/QuadraturePoint.hpp"
#include <algorithm>
#include <cstddef>

namespace derivean::simulation::gravity::kernel {

// Zhang, Cui & Liu (2009), §4.2, degree eight. Expand the seven symmetry orbits at compile time.
inline constexpr auto distantQuadrature = []() consteval {
    std::array<QuadraturePoint, 46> points{};
    std::size_t count = 0;
    const auto orbit = [&](double repeated, double third, double fourth, double massFraction) {
        std::array coordinates{repeated, repeated, third, fourth};
        std::ranges::sort(coordinates);
        do {
            points.at(count++) = {coordinates, massFraction};
        } while (std::ranges::next_permutation(coordinates).found);
    };
    const auto triple = [&](double repeated, double massFraction) {
        orbit(repeated, repeated, 1 - 3 * repeated, massFraction);
    };
    const auto pair = [&](double repeated, double third, double massFraction) {
        orbit(repeated, third, 1 - 2 * repeated - third, massFraction);
    };
    triple(.039675423070389901, .0063971477799023213);
    triple(.31448780069809631, .040190448020966172);
    triple(.10198669306270330, .024307975504770321);
    triple(.18420369694919151, .054858892413697440);
    constexpr double repeated = .063436287754539892;
    orbit(repeated, .5 - repeated, .5 - repeated, .035719612234099182);
    pair(.021690162067728005, .71993192203946594, .0071831906978525394);
    pair(.20448008063679571, .58057719012880922, .016372181945319118);
    return points;
}();

} // namespace derivean::simulation::gravity::kernel
