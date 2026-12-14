#include "CheckRestoredAmplitude.hpp"
#include "CheckRestoredGeometry.hpp"
#include "ProductionControl.hpp"
#include "gravity/fn/Gravity.hpp"
#include "initial-equilibrium/fn/Solve.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-archive/ArchiveFault.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/RunExpectations.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdio>

namespace derivean::engine::test {
namespace {
using planetChecks::checked;

planetArchive::Archive zeroAmplitudeControl(const simulation::hydrostatic::HydrostaticGeometry& geometry) {
    return {{1, 42, 1, 0, 0},
            checked(world::assembleMaterialFields(geometry.points, 1)),
            simulation::time::deepTimeBoundary(0, 14'415'511'680'000'000).value(),
            geometry.layerByPoint,
            {}};
}

planetRun::Status advance(planetRun::Status status) {
    WorkQueue workers{1};
    const auto prepared = simulation::time::prepareDeepTimeSample(status.snapshot->sample->time);
    require(prepared.has_value(), "cannot prepare the next Deep Time boundary");
    status.snapshot = checked(planetRun::PlanetModel::advance(*status.snapshot, *prepared, workers, {}));
    status.targetStep = status.configuration.targetStep = prepared->after.step;
    return status;
}

void checkStartingGeometry(const planetRun::Status& status,
                           const simulation::hydrostatic::HydrostaticGeometry& geometry) {
    const auto& snapshot = *status.snapshot;
    const auto& view = snapshot.sample->matter;
    const auto original = checked(world::makeMatterView(geometry.points, 1, geometry.layout));
    const auto surface = checked(world::measureSurfaceReference(original));
    require(status.origin == planetRun::Revision{1, 1, snapshot.sample->time} &&
                snapshot.layerByPoint == geometry.layerByPoint && view->fields->revision == 1,
            "restoring the initial geometry lost the producing run, revision or layers");
    require(view->layout.coverage.lowerMeters == geometry.layout.coverage.lowerMeters &&
                view->layout.coverage.upperMeters == geometry.layout.coverage.upperMeters &&
                view->layout.cellWidthMeters == geometry.layout.cellWidthMeters &&
                view->layout.maximumReferences == geometry.layout.maximumReferences,
            "restoring the initial geometry changed the S07 spatial index layout");
    require(snapshot.reference.fields == view->fields &&
                snapshot.reference.centerOfMassMeters == surface.centerOfMassMeters &&
                snapshot.reference.radiusMeters == surface.radiusMeters,
            std::format("restored S07 center or radius changed, recovered radius {:.17g} m, expected {:.17g} m",
                        snapshot.reference.radiusMeters, surface.radiusMeters));
}

void checkPointSources(planetRun::Status status, std::span<const double> pressurePascalsByPoint) {
    auto snapshot = std::make_shared<planetRun::Snapshot>(*status.snapshot);
    const auto& material = snapshot->material;
    require(material.at(100).pressurePascals != material.at(101).pressurePascals &&
                material.at(199).pressurePascals != material.at(198).pressurePascals,
            "restoration replaced unequal S04 pressures by a common radial value");
    const auto& fields = snapshot->sample->matter->fields;
    require(pressurePascalsByPoint.size() == material.size(), "incomplete S07 point pressure control");
    // Match the S07 pressure recovery budget in VerifyProjection.cpp for this unmixed input.
    constexpr double tolerancePascals = 0.05;
    double maximumErrorPascals = 0;
    std::size_t largestPoint = 0;
    for (std::size_t point = 0; point < material.size(); ++point) {
        const auto actual = material.at(point).pressurePascals;
        const auto expected = pressurePascalsByPoint[point];
        const auto difference = std::abs(actual - expected);
        if (difference > maximumErrorPascals) {
            maximumErrorPascals = difference;
            largestPoint = point;
        }
        require(difference <= tolerancePascals,
                std::format("restored S04 point {} has {:.17g} Pa, expected {:.17g} Pa within {} Pa", point, actual,
                            expected, tolerancePascals));
        require(snapshot->mechanics.field->massesKilograms.at(point) ==
                        world::componentMassKilograms(world::pointComponents(*fields, point)) &&
                    material.at(point).internalEnergyJoules == fields->internalEnergyJoules.at(point),
                std::format("restored S04 energy or S05 mass differs from S01 point {}", point));
    }
    std::printf("S10 | %zu unmixed points at 0 s, maximum pressure error %.17g Pa at %zu, got %.17g Pa, "
                "expected %.17g Pa within %.17g Pa\n",
                material.size(), maximumErrorPascals, largestPoint, material.at(largestPoint).pressurePascals,
                pressurePascalsByPoint[largestPoint], tolerancePascals);
    auto unbound = std::make_shared<planetRun::Snapshot>(*snapshot);
    unbound->motion = std::make_shared<const simulation::motion::MotionReport>(*snapshot->motion);
    status.snapshot = std::move(unbound);
    const auto mismatched = planetRestoration::encode(status);
    require(!mismatched && mismatched.error().contains("incomplete or unrelated S04, S05"),
            "production capture accepted a replacement motion report with identical values");
    const auto other = std::make_shared<const world::MaterialFields>(*fields);
    snapshot->mechanics.field = checked(simulation::gravity::assembleGravityField(other));
    status.snapshot = std::move(snapshot);
    const auto capture = planetRestoration::encode(status);
    require(!capture && capture.error().contains("incomplete or unrelated S04, S05"),
            "production capture accepted S05 from a different S01 source with identical values");
}

void checkResealedArchive(const planetRun::Status& status) {
    const auto original = checked(planetRestoration::encode(status));
    const auto& fields = *status.snapshot->sample->matter->fields;
    // V2 offsets for k = 0 and k = 1 at 10 s. Both reduced clock magnitudes occupy one byte.
    constexpr std::size_t firstPoint = 111;
    constexpr std::size_t firstEnergy = firstPoint + 12 + 4 * 3 * 8;
    const auto firstMass = firstPoint + 140 * fields.extents.size() + 4;
    const auto first = world::pointComponents(fields, 0);
    require(first.size() == 2 && first[0].component == simulation::thermodynamics::ironComponent &&
                first[1].component == simulation::thermodynamics::forsteriteComponent,
            "resealed control needs Fe and Mg2SiO4 at point zero");
    const double iron = first[0].kilograms;
    const double silicate = first[1].kilograms;
    const auto total = iron + silicate;
    const auto change = std::ldexp(1., std::ilogb(std::min(iron, silicate)) - 10);
    require((iron + change) + (silicate - change) == total,
            "balanced tampering must preserve the exact mass of the first owner");

    const auto modify = [&](double ironKilograms, double silicateKilograms, double energyJoules,
                            std::string_view expected) {
        auto bytes = original;
        const auto writeScalar = [&](std::size_t offset, double value) {
            archiveFault::writeUnsigned(bytes, offset, std::bit_cast<std::uint64_t>(value), 8);
        };
        writeScalar(firstMass, ironKilograms);
        writeScalar(firstMass + 12, silicateKilograms);
        writeScalar(firstEnergy, energyJoules);
        const auto damaged = planetArchive::decodeArchive(bytes);
        require(!damaged && damaged.error().contains("checksum"), "corruption did not invalidate the original CRC");
        archiveFault::seal(bytes);
        const auto accepted = checked(planetArchive::decodeArchive(bytes));
        require(accepted.matter->components.at(0).kilograms == ironKilograms &&
                    accepted.matter->components.at(1).kilograms == silicateKilograms &&
                    accepted.matter->internalEnergyJoules.at(0) == energyJoules,
                "v2 mutation did not reach the intended fields");
        const auto opened = planetRestoration::decode(bytes, 2, 1);
        require(!opened && opened.error().contains(expected),
                std::format("resealed v2 expected '{}', got '{}'", expected, opened ? "success" : opened.error()));
        return accepted.matter;
    };
    constexpr std::string_view massError = "Production planet component masses";
    const auto energy = fields.internalEnergyJoules.front();
    modify(iron + change, silicate, energy, massError);
    modify(iron, silicate - change, energy, massError);
    const auto changed = modify(iron + change, silicate - change, energy, massError);
    const auto captured = planetRestoration::encode(captureWithFields(status, changed));
    require(!captured && captured.error().contains(massError), "capture accepted unbalanced constituent masses");
    for (const double joulesPerKilogram : {-1e18, 1e18}) {
        modify(iron, silicate, total * joulesPerKilogram, "Outside the S04 material domain");
    }
    require(checked(planetRestoration::encode(status)) == original, "a rejected archive changed the retained boundary");
}
} // namespace

void checkRestoredAmplitude() {
    const auto equilibrium = checked(simulation::initialEquilibrium::solve({}, 4, 0, 0));
    auto archive = zeroAmplitudeControl(equilibrium.geometry);
    const auto quiet = checked(planetRestoration::decode(checked(planetArchive::encodeArchive(archive)), 2, 1));
    require(quiet.configuration.mixingAmplitude == 0, "load changed zero mixing amplitude");
    auto expected = archive;
    expected.metadata.originRunIdentity = quiet.runIdentity;
    require(checked(planetRestoration::encode(quiet)) == checked(planetArchive::encodeArchive(expected)),
            "restoration replaced unequal S07 point inventories by shell values");
    checkStartingGeometry(quiet, equilibrium.geometry);
    checkPointSources(quiet, equilibrium.pressurePascalsByPoint);
    checkResealedArchive(quiet);

    auto small = archive;
    auto smallFields = std::make_shared<world::MaterialFields>(*archive.matter);
    for (auto& component : smallFields->components) {
        component.kilograms /= 1024;
    }
    small.matter = std::move(smallFields);
    const auto smallArchive = checked(planetArchive::encodeArchive(small));
    const auto smallPlanet = planetRestoration::decode(smallArchive, 2, 1);
    require(!smallPlanet && smallPlanet.error().contains("Production planet component masses"),
            "production load accepted a smaller planet with the correct S07 fractions");
    const auto quietAfterStep = advance(quiet);
    const auto quietSaved = checked(planetArchive::decodeArchive(checked(planetRestoration::encode(quietAfterStep))));
    require(quietSaved.metadata.mixingAmplitude == 0 && quietSaved.time.step == 1 && quietSaved.matter->revision == 2 &&
                quietSaved.matter->extents.size() == quietAfterStep.snapshot->layerByPoint.size(),
            "restored zero-amplitude control lost the next physical boundary");

    auto mixedFields = std::make_shared<world::MaterialFields>(*archive.matter);
    auto& iron = mixedFields->components[0].kilograms;
    auto& silicate = mixedFields->components[1].kilograms;
    const double exchangedKilograms = (iron + silicate) / 1024;
    iron += exchangedKilograms;
    silicate -= exchangedKilograms;
    // Transfer equal opposite component masses across layers without changing either owner's mass.
    const auto neighbor = mixedFields->componentOffsets[20];
    mixedFields->components[neighbor].kilograms -= exchangedKilograms;
    mixedFields->components[neighbor + 1].kilograms += exchangedKilograms;
    archive.matter = std::move(mixedFields);

    archive.metadata.mixingAmplitude = 0.01;
    const auto mixed = checked(planetRestoration::decode(checked(planetArchive::encodeArchive(archive)), 2, 1));
    checkResealedArchive(mixed);
    const auto mixedAfterStep = advance(mixed);
    checkResealedArchive(mixedAfterStep);
    checkRefinedRestore(mixedAfterStep);
    const auto mixedSaved = checked(planetArchive::decodeArchive(checked(planetRestoration::encode(mixedAfterStep))));
    require(mixedSaved.metadata.mixingAmplitude == 0.01 && mixedSaved.time.step == 1 &&
                mixedSaved.matter->revision == 2 &&
                mixedSaved.matter->extents.size() == mixedAfterStep.snapshot->layerByPoint.size(),
            "restored composition contrast lost the next physical boundary");

    archive.metadata.mixingAmplitude = 0;
    const auto falseMetadata = checked(planetArchive::encodeArchive(archive));
    const auto opened = planetRestoration::decode(falseMetadata, 2, 1);
    require(!opened && opened.error().contains("Zero mixing amplitude requires the S07 composition"),
            std::format("false zero mixing amplitude accepted or misdiagnosed: {}",
                        opened ? "successful publication candidate" : opened.error()));

    auto falselyQuiet = mixed;
    falselyQuiet.configuration.mixingAmplitude = 0;
    const auto falselyEncoded = planetRestoration::encode(falselyQuiet);
    require(!falselyEncoded && falselyEncoded.error().contains("Zero mixing amplitude requires the S07 composition"),
            "production capture accepted composition contrast under zero mixing amplitude");
}
} // namespace derivean::engine::test
