// 407 lines. The contact checks share one inventory fixture, observation helpers, and balance tolerance.
#include "TransferChecks.hpp"
#include "PartitionBudgetChecks.hpp"
#include "interval/fn/Intervals.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/fn/ResolveRefinementFluxes.hpp"
#include "refinement-flux/schema/RefinementEnergyExchange.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "refinement-flux/schema/RefinementFluxPoint.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace derivean::engine::test::interaction {
namespace {
namespace interval = simulation::interval;
namespace refinement = simulation::refinement;
namespace transfer = simulation::transfer;
using simulation::time::PhysicalInterval;
using world::SpaceBox;
using world::Vector3Double;
constexpr Vector3Double translationMeters{-2'496'000, 1'872'000, 2'340'000};
constexpr SpaceBox localBounds{{-1, -1, -4}, {3, 2, 4}};
constexpr double leftCutMeters = 0.5;
constexpr double relativeBalanceTolerance = 1e-10;

void require(bool condition, std::string_view message) {
    if (!condition) {
        throw std::runtime_error(std::string(message));
    }
}

template <class Value, class Error> Value checked(std::expected<Value, Error> result, std::string_view message) {
    if (!result) {
        if constexpr (std::same_as<Error, std::string>) {
            throw std::runtime_error(std::string(message) + ": " + result.error());
        } else {
            throw std::runtime_error(std::string(message));
        }
    }
    return std::move(*result);
}

void compare(double actual, double expected, double scale, std::string_view measurement) {
    const double tolerance = relativeBalanceTolerance * scale;
    if (!(std::abs(actual - expected) <= tolerance)) {
        std::cerr << measurement << " actual=" << actual << " expected=" << expected << " tolerance=" << tolerance
                  << '\n';
        throw std::runtime_error("interaction balance exceeded its tolerance");
    }
}

SpaceBox planetRegion(SpaceBox region) {
    return world::planetBox(region, translationMeters);
}

world::MatterView makePair(double speedMetersPerSecond, double gapMeters = 0, double slope = 0) {
    const auto body = [&](double faceMeters, double heightMeters) -> world::MaterialPointInput {
        world::MaterialVolume extent{
            {Vector3Double{0, 0, faceMeters}, {2, 0, faceMeters}, {0, 1, faceMeters}, {0, 0, heightMeters}}};
        for (auto& corner : extent.cornersMeters) {
            corner.coordinateZ += slope * corner.coordinateY;
            corner = world::addVectors(corner, translationMeters);
        }
        return {extent, {{7, 60}, {19, 40}}, 256, {0, 0, 100 * speedMetersPerSecond}};
    };
    const std::array points{body(0, -3), body(gapMeters, 3 + gapMeters)};
    return checked(world::makeMatterView(points, 18, {planetRegion(localBounds), 1, 200}), "build shared face");
}

world::MatterView committed(const world::MatterView& before, std::span<const transfer::RefinementFluxPoint> points) {
    require(points.size() == 2 && points[0].point == 0 && points[1].point == 1,
            "expected both contact owners in order");
    const std::array materials{points[0].material, points[1].material};
    return checked(world::makeMatterView(materials, before->fields->revision + 1, before->layout), "commit fixture");
}

double uniformDensityKineticEnergy(const world::MatterView& view, std::uint32_t point) {
    double momentumSum = 0;
    double squaredMomentumSum = 0;
    for (const auto& corner : view->fields->extents[point].cornersMeters) {
        const auto trace =
            checked(world::sampleMaterialField(*view->fields, point, corner), "evaluate kinetic reference");
        compare(trace.densityKilogramsPerCubicMeter, 100, 100, "uniform density (kg/m³)");
        const double momentum = trace.momentumKilogramMetersPerSecondPerCubicMeter.coordinateZ;
        momentumSum += momentum;
        squaredMomentumSum += momentum * momentum;
    }
    // Powell and Abel, Eq. 3.3, ∫ λᵢ λⱼ = V (1 + δᵢⱼ) / 20. Here V is 1 m³ and ρ is 100 kg/m³.
    return (momentumSum * momentumSum + squaredMomentumSum) / 4000;
}

void checkImpulseEnergy() {
    const auto before = makePair(0);
    const auto root = interval::rootInterval(511);
    const PhysicalInterval sample{29, {1, 10}};
    const std::array proposals{
        transfer::RefinementFlux{0,
                                 1,
                                 root,
                                 root,
                                 {},
                                 0,
                                 0,
                                 {0, 0, 100},
                                 transfer::RefinementContactSelection{before, planetRegion({{0, 0, 0}, {2, 1, 0}})}}};
    // The whole-face centroid has barycentric weights (1/3, 1/3, 1/3, 0).
    // The independently integrated affine motion has K = (8/3) I²/(2 M) with I = 10 N s, M = 100 kg.
    constexpr double energyJoules = 4.0 / 3;
    const std::array conversions{transfer::RefinementEnergyExchange{0, energyJoules},
                                 transfer::RefinementEnergyExchange{1, energyJoules}};
    const auto points = checked(transfer::resolveRefinementFluxes(before, root, sample, proposals, conversions),
                                "settle prescribed impulse energy");
    const auto after = committed(before, points);
    for (std::size_t point = 0; point < points.size(); ++point) {
        compare(uniformDensityKineticEnergy(after, static_cast<std::uint32_t>(point)), energyJoules, energyJoules,
                "internal and bulk kinetic energy (J)");
        compare(before->fields->internalEnergyJoules[point] - after->fields->internalEnergyJoules[point], energyJoules,
                energyJoules, "local internal energy debit (J)");
        compare(after->fields->momentumKilogramMetersPerSecond[point].coordinateZ, point == 0 ? -10 : 10, 10,
                "normal impulse (N s)");
    }
    const std::array bulkOnly{transfer::RefinementEnergyExchange{0, 0.5}, transfer::RefinementEnergyExchange{1, 0.5}};
    const auto insufficient = transfer::resolveRefinementFluxes(before, root, sample, proposals, bulkOnly);
    require(!insufficient && insufficient.error().contains("kinetic"), "bulk kinetic energy accepted on its own");
    const auto firstHalf = checked(interval::intervalPart(root, 0, 2), "split impulse interval");
    auto halfProposal = proposals[0];
    halfProposal.secondInterval = firstHalf;
    const std::array withBoundary{proposals[0], halfProposal};
    const auto wrongTimeline = transfer::resolveRefinementFluxes(before, root, sample, withBoundary, conversions);
    require(!wrongTimeline && wrongTimeline.error().contains("kinetic"), "local energy mismatch at duplicate boundary");
    std::cout << "Contact impulse ±10 N s, local kinetic energy " << energyJoules << " J per owner\n";
}

void checkZeroRateBoundaries() {
    const auto before = makePair(0);
    const auto root = interval::rootInterval(511);
    const auto secondHalf = checked(interval::intervalPart(root, 1, 2), "split zero-rate contact interval");
    const PhysicalInterval sample{29, {1, 10}};
    const SpaceBox left = planetRegion({{0, 0, 0}, {0.5, 1, 0}});
    const SpaceBox right = planetRegion({{0.5, 0, 0}, {2, 1, 0}});
    const transfer::RefinementFlux impulse{0, 1, root, root, {}, 0, 0, {0, 0, 100}, {{before, left}}};
    const transfer::RefinementFlux zero{0, 1, root, secondHalf, {}, 0, 0, {}, {{before, right}}};
    auto secondZero = zero;
    secondZero.contact->region = planetRegion({{0.75, 0, 0}, {2, 1, 0}});
    // The left crop has area 7/16 m² and face centroid barycentrics (37/84, 5/42, 37/84, 0).
    // Integrate the squared affine impulse as in the whole-face control, with M = 100 kg.
    constexpr double firstWeight = 5.0 / 42;
    constexpr double secondWeight = 37.0 / 84;
    constexpr double impulseMagnitude = 100.0 * 0.1 * (7.0 / 16);
    constexpr double energyJoules = (20 * (firstWeight * firstWeight + 2 * secondWeight * secondWeight) - 4) *
                                    impulseMagnitude * impulseMagnitude / 200;
    const std::array work{transfer::RefinementEnergyExchange{0, energyJoules},
                          transfer::RefinementEnergyExchange{1, energyJoules}};
    require(checked(transfer::resolveRefinementFluxes(before, root, sample, std::span(&impulse, 1), work),
                    "settle cropped impulse over the whole interval")
                    .size() == 2,
            "cropped impulse must replace both owners");
    const std::array withZero{impulse, zero};
    const std::array withRepeatedZero{impulse, zero, secondZero};
    const auto single = transfer::resolveRefinementFluxes(before, root, sample, withZero, work);
    const auto repeated = transfer::resolveRefinementFluxes(before, root, sample, withRepeatedZero, work);
    if (single || repeated || single.error() != repeated.error() || !single.error().contains("kinetic") ||
        !single.error().contains("581/20")) {
        std::cerr << "One zero crop: " << (single ? "accepted" : single.error())
                  << "\nTwo overlapping zero crops: " << (repeated ? "accepted" : repeated.error()) << '\n';
        throw std::runtime_error("zero-rate declarations did not enforce the same local half-step balance");
    }

    auto covered = impulse;
    covered.secondInterval = secondHalf;
    covered.contact->region.upperMeters.coordinateX = translationMeters.coordinateX + 0.25;
    const std::array withCoveredImpulse{impulse, covered};
    const auto coveredResult = transfer::resolveRefinementFluxes(before, root, sample, withCoveredImpulse, work);
    require(!coveredResult && coveredResult.error() == single.error(), "a covered nonzero crop lost its time boundary");

    const std::array onlyZero{zero, secondZero};
    const std::array noWork{transfer::RefinementEnergyExchange{0, 0}};
    require(checked(transfer::resolveRefinementFluxes(before, root, sample, onlyZero, noWork),
                    "settle two overlapping zero-rate contacts with zero work")
                .empty(),
            "zero-rate contacts must leave the inventory untouched");
    const auto unsupportedWork = transfer::resolveRefinementFluxes(before, root, sample, onlyZero, work);
    require(!unsupportedWork && unsupportedWork.error().contains("kinetic"), "work without an impulse was accepted");
    auto conflicting = withZero;
    conflicting[1].contact->region.lowerMeters.coordinateX -= 0.25;
    const auto overlap = transfer::resolveRefinementFluxes(before, root, sample, conflicting, work);
    require(!overlap && overlap.error().contains("conflicting rates"), "a zero rate masked a conflicting impulse");

    conflicting[1].contact.reset();
    const auto legacy = transfer::resolveRefinementFluxes(before, root, sample, conflicting, work);
    require(!legacy && legacy.error().contains("without an explicit contact selection"),
            "legacy full-face overlap with an explicit crop was accepted");
    auto inverted = zero;
    inverted.contact->region.upperMeters.coordinateX = inverted.contact->region.lowerMeters.coordinateX - 1;
    const auto invalid = transfer::resolveRefinementFluxes(before, root, sample, std::span(&inverted, 1));
    require(!invalid && invalid.error().contains("finite ordered crop"), "an inverted contact crop was accepted");

    const auto separated = makePair(0, 0.015625);
    auto gapProposals = withRepeatedZero;
    for (auto& proposal : gapProposals) {
        proposal.contact->source = separated;
    }
    require(checked(transfer::resolveRefinementFluxes(separated, root, sample, gapProposals, noWork),
                    "evaluate the same declarations across vacuum")
                .empty(),
            "declarations across vacuum must leave the inventory untouched");
    std::cout << "Contact midpoint at 29.05 s enforced for one or two zero-rate crops, analytic kinetic residual "
              << -energyJoules / 4 << " J per owner\n";
}

void checkSelectedPatches() {
    const auto before = makePair(4);
    const auto root = interval::rootInterval(509);
    const PhysicalInterval sample{17, 4};
    const auto middle = checked(interval::subinterval(root, {1, 4}, {3, 4}), "middle substep");
    const auto late = checked(interval::subinterval(root, {1, 2}, {1, 1}), "late substep");
    const auto firstHalf = checked(interval::intervalPart(root, 0, 2), "first half substep");
    const SpaceBox left = planetRegion({{0, 0, 0}, {leftCutMeters, 1, 0}});
    const SpaceBox widerLeft = planetRegion({{-1, -1, -1}, {leftCutMeters, 2, 1}});
    const SpaceBox right = planetRegion({{leftCutMeters, 0, 0}, {2, 1, 0}});
    const transfer::RefinementFlux leftFlux{
        0, 1, root, middle, {{19, 1}, {7, 2}}, 16, 24, {0, 0, 12}, transfer::RefinementContactSelection{before, left}};
    const transfer::RefinementFlux oppositeVisit{1,
                                                 0,
                                                 late,
                                                 root,
                                                 {{7, -2}, {31, 0}, {19, -1}},
                                                 -16,
                                                 -24,
                                                 {0, 0, -12},
                                                 transfer::RefinementContactSelection{before, widerLeft}};
    auto rightFlux = oppositeVisit;
    rightFlux.firstInterval = middle;
    rightFlux.secondInterval = firstHalf;
    rightFlux.contact->region = right;
    refinement::RefinementFluxBatch batch{{leftFlux, rightFlux, oppositeVisit}, {}};
    const auto started = std::chrono::steady_clock::now();
    const auto settle = [&] {
        return transfer::resolveRefinementFluxes(before, root, sample, batch.fluxes, batch.energyExchanges);
    };
    const auto after = committed(before, checked(settle(), "settle asymmetric cropped visits"));
    const auto elapsed = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - started);
    for (std::uint32_t point = 0; point < 2; ++point) {
        for (const auto& corner : after->fields->extents[point].cornersMeters) {
            const auto trace =
                checked(world::sampleMaterialField(*after->fields, point, corner), "check advected velocity");
            compare(trace.velocityMetersPerSecond.value().coordinateZ, 4, 4, "advected velocity (m/s)");
        }
    }
    // The left 7/16 m² patch lasts 3 s and the right 9/16 m² patch lasts 1 s, for 15/8 m² s.
    const Vector3Double origin{translationMeters.coordinateX - 1, translationMeters.coordinateY - 2,
                               translationMeters.coordinateZ};
    const std::array regions{planetRegion({localBounds.lowerMeters, {3, 2, 0}}),
                             planetRegion({{-1, -1, 0}, localBounds.upperMeters}), planetRegion(localBounds)};
    const std::array directions{-1.0, 1.0, 0.0};
    for (std::size_t region = 0; region < regions.size(); ++region) {
        const auto initial = checked(world::readVolume(before, regions[region], origin), "read starting balance");
        const auto final = checked(world::readVolume(after, regions[region], origin), "read settled balance");
        const double direction = directions[region];
        const double contributionScale = direction == 0 ? 2 : 1;
        compare(final.components.at(0).kilograms - initial.components.at(0).kilograms, direction * 3.75,
                contributionScale * 3.75, "component 7 (kg)");
        compare(final.components.at(1).kilograms - initial.components.at(1).kilograms, direction * 1.875,
                contributionScale * 1.875, "component 19 (kg)");
        compare(final.internalEnergyJoules - initial.internalEnergyJoules, direction * 30, contributionScale * 30,
                "internal energy (J)");
        const double momentumChange =
            final.momentumKilogramMetersPerSecond.coordinateZ - initial.momentumKilogramMetersPerSecond.coordinateZ;
        compare(momentumChange, direction * 22.5, contributionScale * 22.5, "linear momentum (kg m/s)");
        // Every material trace moves at 4 m/s, so K = 2 p_z even after the affine mass exchange.
        compare(momentumChange * 2, direction * 45, contributionScale * 45, "kinetic energy (J)");
        const auto torque = world::subtractVectors(final.angularMomentum.value().kilogramMetersSquaredPerSecond,
                                                   initial.angularMomentum.value().kilogramMetersSquaredPerSecond);
        compare(torque.coordinateX, direction * 53.625, contributionScale * 53.625, "angular momentum X (kg m²/s)");
        compare(torque.coordinateY, direction * -33, contributionScale * 33, "angular momentum Y (kg m²/s)");
    }
    auto whole = leftFlux;
    whole.firstInterval = checked(interval::subinterval(root, {1, 4}, {1, 1}), "whole reference duration");
    whole.secondInterval = root;
    whole.contact->region = planetRegion({{0, 0, 0}, {2, 1, 0}});
    const auto reference = checked(transfer::resolveRefinementFluxes(before, root, sample, std::span(&whole, 1)),
                                   "settle reference for whole and piecewise contact support");
    whole.firstInterval = late;
    batch.fluxes.push_back(whole);
    std::ranges::reverse(batch.fluxes);
    const auto overlapping = checked(settle(), "settle whole and cropped visits over different substeps");
    require(reference.size() == overlapping.size() &&
                std::ranges::equal(
                    reference, overlapping,
                    [](const auto& first, const auto& second) {
                        return first.point == second.point && first.material.components == second.material.components &&
                               first.material.internalEnergyJoules == second.material.internalEnergyJoules &&
                               first.material.momentumKilogramMetersPerSecond ==
                                   second.material.momentumKilogramMetersPerSecond &&
                               std::ranges::equal(first.material.fieldGradients, second.material.fieldGradients,
                                                  [](const auto& left, const auto& right) {
                                                      return left.quantity == right.quantity &&
                                                             left.component == right.component &&
                                                             left.derivativePerMeter == right.derivativePerMeter;
                                                  });
                    }),
            "whole and cropped visits changed the reference inventory");
    std::ranges::reverse(batch.fluxes);
    batch.fluxes.pop_back();
    batch.fluxes[1].contact->region.lowerMeters.coordinateX -= 0.25;
    batch.fluxes[1].internalEnergyJoulesPerSquareMeterSecond -= 1;
    auto failure = settle();
    require(!failure && failure.error().contains("conflicting rates"), "partly overlapping crops accepted");
    batch.fluxes[1] = rightFlux;
    batch.fluxes[2].internalEnergyJoulesPerSquareMeterSecond = -15;
    failure = settle();
    require(!failure && failure.error().contains("conflicting rates"), "conflicting rates accepted");
    batch.fluxes[2] = oppositeVisit;
    const auto otherView = checked(world::rebuildIndex(before, before->layout), "rebuild same material index");
    batch.fluxes[2].contact->source = otherView;
    failure = settle();
    require(!failure && failure.error().contains("current matter view"),
            "different snapshot with same fields accepted");
    const auto gap = makePair(4, 0.015625);
    auto gapFlux = leftFlux;
    gapFlux.contact->source = gap;
    require(
        checked(transfer::resolveRefinementFluxes(gap, root, sample, std::span(&gapFlux, 1)), "inspect gap").empty(),
        "flux transferred across vacuum");
    std::cout << "Contact transfer 2 crops, 3 visits, 15/8 m² s once, settle and commit " << elapsed.count() << " µs\n";
}

void checkPartiallyOverlappingFootprints() {
    const auto root = interval::rootInterval(513);
    const auto middle = checked(interval::subinterval(root, {1, 4}, {3, 4}), "middle partial overlap");
    const PhysicalInterval sample{29, 4};
    for (const double slope : {0.0, 1.0}) {
        const auto before = makePair(4, 0, slope);
        const auto rectangle = planetRegion({{0, 0, -1}, {1, 0.5, 2}});
        const auto largerTriangle = planetRegion({{0.25, 0.125, -1}, {1.75, 0.875, 2}});
        const std::array proposals{
            transfer::RefinementFlux{0, 1, root, root, {{7, 1}}, 32, 8, {0, 0, 4}, {{before, rectangle}}},
            transfer::RefinementFlux{1, 0, middle, root, {{7, -1}}, -32, -8, {0, 0, -4}, {{before, largerTriangle}}}};
        const auto result = checked(transfer::resolveRefinementFluxes(before, root, sample, proposals),
                                    "settle two overlapping patches with exposed remnants");
        require(result.size() == 2, "partial overlap must update both owners");
        // The larger crop leaves two strips of the rectangle uncovered. In the XY projection the two crops
        // have areas 1/2 and 9/16 m², and their intersection has area 9/32 m². Integrate the rectangle for
        // 4 s and the triangle minus the intersection for 2 s. The projected first moments are 191/128 m³ s
        // in X and 191/256 m³ s in Y. Tilt scales the true area and both moments by √(1+slope²).
        const double areaScale = std::hypot(1, slope);
        const double massKilograms = (41.0 / 16) * areaScale;
        const double heatJoules = 32 * massKilograms;
        const double normalImpulse = 4 * massKilograms;
        const double angularChangeX = (191.0 / 64) * areaScale;
        const double angularChangeY = (191.0 / 32) * areaScale;
        for (const auto& owner : result) {
            const double direction = owner.point == 0 ? -1 : 1;
            const auto body = checked(world::makeMatterView(std::span(&owner.material, 1), 19, before->layout),
                                      "isolate one settled owner for its moment balance");
            const auto reading = checked(world::readVolume(body, planetRegion(localBounds), translationMeters),
                                         "read subtracted patch moment balance");
            const auto& angular = reading.angularMomentum.value().kilogramMetersSquaredPerSecond;
            compare(reading.components.at(0).kilograms - 60, direction * massKilograms, massKilograms,
                    "partial crop component (kg)");
            compare(reading.internalEnergyJoules - 256, direction * heatJoules, heatJoules, "partial crop energy (J)");
            compare(reading.momentumKilogramMetersPerSecond.coordinateZ - 400, direction * normalImpulse, normalImpulse,
                    "partial crop impulse (N s)");
            compare(angular.coordinateX - 100, direction * angularChangeX, angularChangeX,
                    "partial crop angular change X (kg m²/s)");
            compare(angular.coordinateY + 200, -direction * angularChangeY, angularChangeY,
                    "partial crop angular change Y (kg m²/s)");
        }
    }
}
} // namespace

bool checkTransfers() {
    try {
        checkSelectedPatches();
        checkPartiallyOverlappingFootprints();
        checkImpulseEnergy();
        checkZeroRateBoundaries();
        return checkPartitionBudget();
    } catch (const std::exception& error) {
        std::cerr << "Contact transfer checks: " << error.what() << '\n';
        return false;
    }
}
} // namespace derivean::engine::test::interaction
