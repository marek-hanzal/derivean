#include "granular-material/constant/AquariumSandReference.hpp"
#include "granular-slope/fn/RelaxGranularSlope.hpp"
#include "granular-surface-fixture/constant/GranularSurfaceLabReference.hpp"
#include "granular-surface-fixture/fn/MakeGranularSurfaceLab.hpp"
#include "granular-surface-fixture/fn/MeasureAxialCellDistance.hpp"
#include "granular-surface/fn/MeasureGranularSurface.hpp"
#include "granular-surface/fn/RelaxGranularSurface.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

namespace {

using granularSurfaceLab::AxialCell;

[[nodiscard]] AxialCell rotateOneSector(AxialCell cell) noexcept {
    return {-cell.row, cell.column + cell.row};
}

[[nodiscard]] bool near(double first, double second) noexcept {
    return std::abs(first - second) < 1e-12;
}

} // namespace

int runGranularSurfaceTests() {
    using namespace granularSurface;
    using namespace granularSurfaceLab;
    int failures = 0;
    const auto check = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Granular surface: %s\n", message);
        }
    };

    constexpr granularSlope::GranularSlopeGeometry geometry{1.0, 1.0, 1.0};
    const granularMaterial::GranularMaterial material{1.0, std::numbers::pi / 4.0, std::atan(0.5)};
    constexpr std::array pairFace{GranularSurfaceFace{0, 1}};
    const auto pairBefore = GranularSurfaceState{{2.0, 0.0}, {0.0}};
    const auto pair = relaxGranularSurface(geometry, material, pairFace, pairBefore);
    const auto knownPair = granularSlope::relaxGranularSlope(geometry, material, {2.0, 0.0});
    check(pair && knownPair && near(pair->cellMassKilograms[0], knownPair->leftMassKilograms) &&
        near(pair->cellMassKilograms[1], knownPair->rightMassKilograms) &&
        near(pair->dissipatedEnergyJoules, knownPair->dissipatedEnergyJoules),
        "an isolated face recovers the exact two-cell relaxation");
    const auto resting = relaxGranularSurface(geometry, material, pairFace, {{1.0, 0.25}, {0.0}});
    const auto sliding = relaxGranularSurface(geometry, material, pairFace, {{1.0, 0.25}, {0.1}});
    const auto reversed = relaxGranularSurface(geometry, material, pairFace, {{1.0, 0.25}, {-0.1}});
    check(resting && sliding && reversed && resting->faceTransferKilograms[0] == 0.0 &&
        near(sliding->faceTransferKilograms[0], 0.125) && reversed->faceTransferKilograms[0] == 0.0,
        "only a face already sliding downhill moves between the start and stop thresholds");
    constexpr std::array invalidFace{GranularSurfaceFace{0, 2}};
    auto weightless = geometry;
    weightless.gravityMetersPerSecondSquared = 0.0;
    const auto weightlessPair = relaxGranularSurface(weightless, material, pairFace, pairBefore);
    check(!relaxGranularSurface(geometry, material, invalidFace, pairBefore) && weightlessPair &&
        weightlessPair->cellMassKilograms == pairBefore.cellMassKilograms,
        "invalid topology is rejected and zero gravity preserves the inventory");

    const auto lab = makeGranularSurfaceLab();
    const auto& sand = granularMaterial::referenceAquariumSand;
    auto oppositeFaceOrder = lab.faces;
    std::ranges::reverse(oppositeFaceOrder);
    auto state = lab.initial;
    auto oppositeState = lab.initial;
    const auto initial = measureGranularSurface(granularLabGeometry, sand, state);
    bool balanced = initial.has_value();
    bool traversalInvariant = true;
    bool rotationInvariant = true;
    bool reachedSecondRing = false;
    bool settled = false;
    for (std::size_t step = 0; step < granularLabStepBudget; ++step) {
        const auto next = relaxGranularSurface(granularLabGeometry, sand, lab.faces, state);
        const auto oppositeNext = relaxGranularSurface(granularLabGeometry, sand, oppositeFaceOrder, oppositeState);
        if (!next || !oppositeNext || !initial) {
            break;
        }
        const auto readings = measureGranularSurface(granularLabGeometry, sand, *next);
        balanced = balanced && readings && near(readings->totalMassKilograms, granularLabInventoryKilograms) &&
            near(readings->gravitationalEnergyJoules + next->dissipatedEnergyJoules, initial->gravitationalEnergyJoules) &&
            next->dissipatedEnergyJoules >= state.dissipatedEnergyJoules;
        traversalInvariant = traversalInvariant && near(next->dissipatedEnergyJoules, oppositeNext->dissipatedEnergyJoules);
        for (std::size_t cellIndex = 0; cellIndex < lab.cells.size(); ++cellIndex) {
            const auto cell = lab.cells[cellIndex];
            const double mass = next->cellMassKilograms[cellIndex];
            traversalInvariant = traversalInvariant && near(mass, oppositeNext->cellMassKilograms[cellIndex]);
            const auto rotated = rotateOneSector(cell);
            const auto neighbor = std::ranges::find_if(lab.cells, [rotated](AxialCell candidate) {
                return candidate.column == rotated.column && candidate.row == rotated.row;
            });
            rotationInvariant = rotationInvariant && neighbor != lab.cells.end() &&
                near(mass, next->cellMassKilograms[static_cast<std::size_t>(neighbor - lab.cells.begin())]);
            if (axialCellDistance(cell, {0, 0}) == granularLabRadiusInCells && mass > 0.0) {
                reachedSecondRing = true;
                check(step != 0, "the second ring only receives mass after the first ring has moved");
            }
        }
        if (std::ranges::all_of(next->faceTransferKilograms, [](double transfer) { return transfer == 0.0; })) {
            settled = true;
            break;
        }
        state = *next;
        oppositeState = *oppositeNext;
    }
    check(lab.cells.size() == 19 && lab.faces.size() == 42 && reachedSecondRing && settled,
        "sand spreads across the two hexagonal rings and comes to rest");
    check(balanced && traversalInvariant && rotationInvariant && state.dissipatedEnergyJoules > 0.0,
        "the lab preserves mass, energy, sixfold symmetry and the result under reversed face traversal");
    return failures;
}

} // namespace derivean::simulation::test
