#include "CheckRestoredAmplitude.hpp"
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "initial-planet/schema/Parameters.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/RunExpectations.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <array>

namespace derivean::engine::test {
namespace {
using planetChecks::checked;

planetArchive::Archive zeroAmplitudeControl() {
    namespace thermal = simulation::thermodynamics;
    constexpr simulation::initialPlanet::Parameters initial;
    constexpr double massKilograms = 1e12;
    const std::array components{
        world::ComponentMass{thermal::ironComponent, massKilograms * initial.ironMassFraction},
        world::ComponentMass{thermal::forsteriteComponent, massKilograms * initial.silicateMassFraction}};
    const std::array laws{thermal::ironLaw(), thermal::forsteriteLaw()};
    const auto state = thermal::evaluateAtPressureAndTemperature(components, laws, 1e9, 1500);
    require(state.has_value(), "cannot prepare the S07 composition control");
    const simulation::hydrostatic::GeometryLayer shell{components, state->volumeCubicMeters,
                                                       state->internalEnergyJoules};
    const std::array shells{shell, shell, shell, shell};
    auto geometry = simulation::hydrostatic::buildHydrostaticGeometry(shells, 0, 0);
    require(geometry.has_value(), "cannot build the S07 composition control");
    return {{1, 42, 1, 0, 0},
            checked(world::assembleMaterialFields(geometry->points, 1)),
            simulation::time::deepTimeBoundary(0, 16).value(),
            std::move(geometry->layerByPoint),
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
} // namespace

void checkRestoredAmplitude() {
    auto archive = zeroAmplitudeControl();
    const auto quiet = checked(planetRestoration::decode(checked(planetArchive::encodeArchive(archive)), 2, 1));
    require(quiet.configuration.mixingAmplitude == 0, "load changed zero mixing amplitude");
    const auto quietAfterStep = advance(quiet);
    const auto quietSaved = checked(planetArchive::decodeArchive(checked(planetRestoration::encode(quietAfterStep))));
    require(quietSaved.metadata.mixingAmplitude == 0 && quietSaved.time.step == 1 &&
                quietSaved.matter->extents.size() == 200,
            "restored zero-amplitude control must stay at 200 owners and save the next boundary");

    auto mixedFields = std::make_shared<world::MaterialFields>(*archive.matter);
    auto& iron = mixedFields->components[0].kilograms;
    auto& silicate = mixedFields->components[1].kilograms;
    const double exchangedKilograms = (iron + silicate) / 1024;
    iron += exchangedKilograms;
    silicate -= exchangedKilograms;
    archive.matter = std::move(mixedFields);

    archive.metadata.mixingAmplitude = 0.01;
    const auto mixed = checked(planetRestoration::decode(checked(planetArchive::encodeArchive(archive)), 2, 1));
    const auto mixedAfterStep = advance(mixed);
    const auto mixedSaved = checked(planetArchive::decodeArchive(checked(planetRestoration::encode(mixedAfterStep))));
    require(mixedSaved.metadata.mixingAmplitude == 0.01 && mixedSaved.time.step == 1 &&
                mixedSaved.matter->extents.size() > 200,
            "restored composition contrast must refine and save the next boundary");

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
