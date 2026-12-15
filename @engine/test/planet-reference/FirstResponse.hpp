#pragma once
#include "Study.hpp"
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::test::planetReference {
struct FirstResponse {
    std::vector<Vector3Double> initial;
    std::vector<Vector3Double> measured;
};

[[nodiscard]] FirstResponse firstResponse(const planetRun::Snapshot& initial, const planetRun::Snapshot& after);
void compareStrength(unsigned seed, const FirstResponse& control, const FirstResponse& full, const FirstResponse& half);
} // namespace derivean::engine::test::planetReference
