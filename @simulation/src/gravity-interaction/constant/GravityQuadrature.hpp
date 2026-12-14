#pragma once
#include "gravity-interaction/schema/QuadratureNode.hpp"
#include <algorithm>
#include <stdexcept>

namespace derivean::simulation::gravity {
// Witherden and Vincent, equations 14–15 and section 5 (docs/credits.md).
// Each sorted barycentric tuple represents all distinct permutations. Weights sum to one per rule.
template <std::size_t nodeCount, std::size_t cornerCount>
consteval auto symmetricRule(std::initializer_list<QuadratureNode<cornerCount>> generators) {
    std::array<QuadratureNode<cornerCount>, nodeCount> nodes{};
    std::size_t next = 0;
    for (auto generator : generators) {
        do {
            nodes.at(next++) = generator;
        } while (std::ranges::next_permutation(generator.coordinates).found);
    }
    if (next != nodeCount) {
        throw std::logic_error("Incomplete gravity quadrature");
    }
    return nodes;
}

inline constexpr auto faceDegreeFour = symmetricRule<6, 3>({
    {{0.10810301816807023, 0.4459484909159649, 0.4459484909159649}, 0.22338158967801147},
    {{0.09157621350977074, 0.09157621350977074, 0.8168475729804585}, 0.10995174365532187},
});

inline constexpr auto faceDegreeSix = symmetricRule<12, 3>({
    {{0.06308901449150223, 0.06308901449150223, 0.8738219710169955}, 0.05084490637020682},
    {{0.24928674517091043, 0.24928674517091043, 0.5014265096581791}, 0.11678627572637937},
    {{0.053145049844816945, 0.3103524510337844, 0.6365024991213987}, 0.08285107561837357},
});

inline constexpr auto volumeDegreeFive = symmetricRule<14, 4>({
    {{0.06734224221009817, 0.3108859192633006, 0.3108859192633006, 0.3108859192633006}, 0.11268792571801585},
    {{0.09273525031089122, 0.09273525031089122, 0.09273525031089122, 0.7217942490673264}, 0.07349304311636196},
    {{0.04550370412564965, 0.04550370412564965, 0.45449629587435036, 0.45449629587435036}, 0.042546020777081466},
});

inline constexpr auto volumeDegreeSix = symmetricRule<24, 4>({
    {{0.04067395853461135, 0.04067395853461135, 0.04067395853461135, 0.877978124396166}, 0.010077211055320643},
    {{0.03298632957317347, 0.3223378901422755, 0.3223378901422755, 0.3223378901422755}, 0.055357181543654724},
    {{0.21460287125915203, 0.21460287125915203, 0.21460287125915203, 0.3561913862225439}, 0.039922750258167494},
    {{0.06366100187501753, 0.06366100187501753, 0.2696723314583158, 0.6030056647916492}, 0.048214285714285716},
});
} // namespace derivean::simulation::gravity
