#include "CheckRestoredAmplitude.hpp"
#include "ProductionControl.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/RunExpectations.hpp"

namespace derivean::engine::test {
namespace {
using planetChecks::checked;

planetArchive::Archive zeroAmplitudeControl() {
    auto geometry = productionControlGeometry();
    return {{1, 42, 1, 0, 0},
            checked(world::assembleMaterialFields(geometry.points, 1)),
            simulation::time::deepTimeBoundary(0, 14'415'511'680'000'000).value(),
            std::move(geometry.layerByPoint),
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

void checkWrongComponentMass(planetArchive::Archive archive, const planetRun::Status& status) {
    auto fields = std::make_shared<world::MaterialFields>(*archive.matter);
    auto& iron = fields->components[0].kilograms;
    auto& silicate = fields->components[1].kilograms;
    // Keep an owner's total mass while breaking the planet-wide balance of each constituent.
    const double transferredKilograms = (iron + silicate) / 1024;
    iron += transferredKilograms;
    silicate -= transferredKilograms;
    archive.matter = fields;
    const auto bytes = checked(planetArchive::encodeArchive(archive));
    const auto generic = checked(planetArchive::decodeArchive(bytes));
    require(generic.matter->components == fields->components, "the general archive changed the supplied masses");
    const auto opened = planetRestoration::decode(bytes, 2, 1);
    require(!opened && opened.error().contains("Production planet component masses"),
            "production load accepted unbalanced constituent masses");
    const auto captured = planetRestoration::encode(captureWithFields(status, fields));
    require(!captured && captured.error().contains("Production planet component masses"),
            "production capture accepted unbalanced constituent masses");
}
} // namespace

void checkRestoredAmplitude() {
    auto archive = zeroAmplitudeControl();
    const auto quiet = checked(planetRestoration::decode(checked(planetArchive::encodeArchive(archive)), 2, 1));
    require(quiet.configuration.mixingAmplitude == 0, "load changed zero mixing amplitude");
    checkWrongComponentMass(archive, quiet);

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
    const auto neighbor = mixedFields->componentOffsets[1];
    mixedFields->components[neighbor].kilograms -= exchangedKilograms;
    mixedFields->components[neighbor + 1].kilograms += exchangedKilograms;
    archive.matter = std::move(mixedFields);

    archive.metadata.mixingAmplitude = 0.01;
    const auto mixed = checked(planetRestoration::decode(checked(planetArchive::encodeArchive(archive)), 2, 1));
    checkWrongComponentMass(archive, mixed);
    const auto mixedAfterStep = advance(mixed);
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
