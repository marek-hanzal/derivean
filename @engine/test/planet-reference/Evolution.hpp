#pragma once
#include "Inventory.hpp"
#include "Projection.hpp"
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::test::planetReference {
struct Evolution {
    std::vector<Vector3Double> fieldChange;
    std::vector<double> radiusChangeMeters;
    double volumeChangeCubicMeters;
    double kineticJoules;
};

[[nodiscard]] Evolution measureEvolution(const planetRun::Snapshot& end, const Projection& initial,
                                         std::span<const Vector3Double> initialField, const Inventory& inventory,
                                         std::span<const OccupiedShell> shells, const spherical::Profile& sphere,
                                         double energyAllowanceJoules);
void compareEvolution(std::string_view pair, const Evolution& first, const Evolution& second, bool identical);
} // namespace derivean::engine::test::planetReference
