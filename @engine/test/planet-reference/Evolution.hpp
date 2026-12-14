#pragma once
#include "Inventory.hpp"
#include "Projection.hpp"
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::test::planetReference {
void diagnoseRejectedBoundary(const planetRun::Snapshot& snapshot, std::uint64_t stepSeconds, std::uint64_t step);

struct Evolution {
    std::vector<Vector3Double> fieldChange;
    std::vector<double> radiusChangeMeters;
    double volumeChangeCubicMeters;
    double kineticJoules;
    double fieldError{};
    double radiusError{};
    double kineticError{};
};

[[nodiscard]] Evolution measureEvolution(const planetRun::Snapshot& end, const Projection& initial,
                                         std::span<const Vector3Double> initialField, const Inventory& inventory,
                                         std::span<const OccupiedShell> shells, const spherical::Profile& sphere,
                                         const planetRun::Snapshot* fine);
void compareEvolution(std::string_view pair, const Evolution& first, const Evolution& second, const Evolution& control,
                      bool identical = false);
} // namespace derivean::engine::test::planetReference
