#include "granular-material/constant/AquariumSandReference.hpp"
#include "granular-surface-fixture/constant/GranularSurfaceLabReference.hpp"
#include "granular-surface-fixture/fn/MakeGranularLabBed.hpp"
#include "granular-surface-fixture/fn/MakeGranularSurfaceLab.hpp"
#include "granular-surface-fixture/fn/MeasureAxialCellEast.hpp"
#include "granular-surface/fn/MeasureGranularSurface.hpp"
#include "granular-surface/fn/RelaxGranularSurface.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <utility>

namespace derivean::simulation::test {

namespace {

using namespace granularSurface;
using namespace granularSurfaceLab;

[[nodiscard]] bool near(double first, double second) noexcept {
    return std::abs(first - second) < 1e-12;
}

[[nodiscard]] std::optional<GranularSurfaceState> settleMeasuredLab(
    const GranularSurfaceLab& lab, std::span<const double> bedElevations) {
    const auto& sand = granularMaterial::referenceAquariumSand;
    auto state = lab.initial;
    const auto initial = measureGranularSurface(granularLabGeometry, sand, state, bedElevations);
    if (!initial) {
        return std::nullopt;
    }
    for (std::size_t step = 0; step < granularLabStepBudget; ++step) {
        auto next = relaxGranularSurface(granularLabGeometry, sand, lab.faces, state, bedElevations);
        const auto readings = next ? measureGranularSurface(granularLabGeometry, sand, *next, bedElevations) : std::nullopt;
        if (!readings || !near(readings->totalMassKilograms, initial->totalMassKilograms) ||
            !near(readings->gravitationalEnergyJoules + next->dissipatedEnergyJoules, initial->gravitationalEnergyJoules) ||
            next->dissipatedEnergyJoules < state.dissipatedEnergyJoules) {
            return std::nullopt;
        }
        if (std::ranges::all_of(next->faceTransferKilograms, [](double transfer) { return transfer == 0.0; })) {
            return next;
        }
        state = std::move(*next);
    }
    return std::nullopt;
}

} // namespace

int runGranularSurfaceBedTests() {
    int failures = 0;
    const auto check = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Granular surface bed: %s\n", message);
        }
    };

    constexpr granularSlope::GranularSlopeGeometry geometry{1.0, 1.0, 1.0};
    const granularMaterial::GranularMaterial material{1.0, std::numbers::pi / 4.0, std::atan(0.5)};
    constexpr std::array faces{GranularSurfaceFace{0, 1}};
    constexpr std::array bed{1.5, 0.0};
    const GranularSurfaceState initial{{1.0, 1.0}, {0.0}};
    const auto start = measureGranularSurface(geometry, material, initial, bed);
    const auto moved = relaxGranularSurface(geometry, material, faces, initial, bed);
    const auto end = moved ? measureGranularSurface(geometry, material, *moved, bed) : std::nullopt;
    check(start && moved && end && near(moved->cellMassKilograms[0], 0.5) && near(moved->cellMassKilograms[1], 1.5) &&
        near(start->gravitationalEnergyJoules, 2.5) && near(end->gravitationalEnergyJoules, 2.0) &&
        near(moved->dissipatedEnergyJoules, 0.5),
        "equal thicknesses drive flow downhill and the bed elevation contributes to stored gravitational energy");
    const auto levelSurface = relaxGranularSurface(geometry, material, faces, {{0.5, 2.0}, {0.0}}, bed);
    const auto changedDatum = relaxGranularSurface(geometry, material, faces, initial, std::array{101.5, 100.0});
    check(levelSurface && levelSurface->faceTransferKilograms[0] == 0.0 && moved && changedDatum &&
        moved->cellMassKilograms == changedDatum->cellMassKilograms && near(moved->dissipatedEnergyJoules, changedDatum->dissipatedEnergyJoules),
        "a level free surface is still and moving the height datum does not change the transfer");

    constexpr std::array steepBed{3.0, 0.0};
    const auto dryDonor = relaxGranularSurface(geometry, material, faces, {{0.0, 0.125}, {0.0}}, steepBed);
    const auto thinDonor = relaxGranularSurface(geometry, material, faces, {{0.125, 0.0}, {0.0}}, steepBed);
    const auto emptied = thinDonor ? relaxGranularSurface(geometry, material, faces, *thinDonor, steepBed) : std::nullopt;
    check(dryDonor && dryDonor->faceTransferKilograms[0] == 0.0 && thinDonor && thinDonor->cellMassKilograms[0] == 0.0 &&
        near(thinDonor->cellMassKilograms[1], 0.125) && near(thinDonor->dissipatedEnergyJoules, 0.375) &&
        emptied && emptied->faceTransferKilograms[0] == 0.0,
        "a face transfers only the available sediment and bare steep bedrock remains fixed");
    check(!relaxGranularSurface(geometry, material, faces, initial, std::array{0.0}) &&
        !measureGranularSurface(geometry, material, initial, std::array{0.0, std::numeric_limits<double>::quiet_NaN()}),
        "an incomplete or nonfinite bed profile is rejected");

    const auto lab = makeGranularSurfaceLab();
    const double grade = granularLabInclineGrade();
    const auto downhill = settleMeasuredLab(lab, makeGranularLabBed(lab.cells, grade));
    const auto mirrored = settleMeasuredLab(lab, makeGranularLabBed(lab.cells, -grade));
    check(downhill && mirrored, "both orientations of the native lab settle while conserving mass and energy at every step");
    if (downhill && mirrored) {
        double eastMoment = 0.0;
        bool mirroredProfile = true;
        for (std::size_t index = 0; index < lab.cells.size(); ++index) {
            const auto cell = lab.cells[index];
            const auto mirror = std::ranges::find_if(lab.cells, [cell](AxialCell candidate) {
                return candidate.column == -cell.column - cell.row && candidate.row == cell.row;
            });
            const auto mirrorIndex = static_cast<std::size_t>(mirror - lab.cells.begin());
            mirroredProfile = mirroredProfile && mirror != lab.cells.end() &&
                near(downhill->cellMassKilograms[index], mirrored->cellMassKilograms[mirrorIndex]);
            eastMoment += downhill->cellMassKilograms[index] * axialCellEastMeters(cell, granularLabPitchMeters);
        }
        check(mirroredProfile && eastMoment > 0.0 && near(downhill->dissipatedEnergyJoules, mirrored->dissipatedEnergyJoules),
            "sediment shifts downhill and reflecting the tilt reflects the settled profile");
    }
    return failures;
}

} // namespace derivean::simulation::test
