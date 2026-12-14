#include "planet-restoration/CheckPlanetRestoration.hpp"
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/CheckRestoredAmplitude.hpp"
#include "planet-restoration/CheckRestoredGeometry.hpp"
#include "planet-restoration/CheckRestoredPlanet.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <limits>
#include <memory>
#include <string_view>
#include <utility>

namespace derivean::engine::test {
namespace {
bool rejects(const planetArchive::Archive& archive, std::string_view expectedReason, std::uint64_t identity = 2) {
    const auto bytes = planetArchive::encodeArchive(archive);
    if (!bytes) {
        std::fprintf(stderr, "S09g restore fixture failed | %s\n", bytes.error().c_str());
        return false;
    }
    const auto result = planetRestoration::decode(*bytes, identity);
    if (result || !result.error().contains(expectedReason)) {
        std::fprintf(stderr, "S09g restore expected '%.*s' | got %s\n", static_cast<int>(expectedReason.size()),
                     expectedReason.data(), result ? "successful publication candidate" : result.error().c_str());
        return false;
    }
    return true;
}
} // namespace

bool checkPlanetRestoration() try {
    checkRestoredGeometry();
    checkRestoredAmplitude();
    checkRestoredPlanet();
    namespace time = simulation::time;
    const std::array components{world::ComponentMass{simulation::thermodynamics::ironComponent, 8e18}};
    // Positive finite S01 inventory at 8000 kg/m³, but 10^18 J/kg far exceeds the S04 energy range.
    const simulation::hydrostatic::GeometryLayer shell{components, 1e15, 8e36};
    const std::array shells{shell, shell, shell, shell};
    const auto geometry = simulation::hydrostatic::buildHydrostaticGeometry(shells, 0, 0);
    if (!geometry) {
        std::fprintf(stderr, "S09g restore geometry fixture failed | %s\n", geometry.error().reason.c_str());
        return false;
    }
    const auto fields = world::assembleMaterialFields(geometry->points, 1);
    if (!fields) {
        std::fprintf(stderr, "S09g restore inventory fixture failed | %s\n", fields.error().c_str());
        return false;
    }
    const planetArchive::Archive archive{
        {1, 42, 1, 0}, *fields, time::deepTimeBoundary(0, 16).value(), geometry->layerByPoint, {}};
    auto missingInitializationVersion = archive;
    missingInitializationVersion.metadata.initializationVersion = 0;
    auto wrongLayer = archive;
    wrongLayer.layerByPoint[20] = 4;
    auto wrongLayerBand = archive;
    wrongLayerBand.layerByPoint[20] = 2;
    auto wrongResolution = archive;
    wrongResolution.metadata.surfaceRefinements = 3;
    auto overlapping = archive;
    auto overlappingFields = std::make_shared<world::MaterialFields>(**fields);
    overlappingFields->extents[20] = overlappingFields->extents[21];
    overlapping.matter = std::move(overlappingFields);
    auto degenerate = archive;
    auto degenerateFields = std::make_shared<world::MaterialFields>(**fields);
    auto& corners = degenerateFields->extents.front().cornersMeters;
    corners[0] = corners[1];
    degenerate.matter = std::move(degenerateFields);
    auto wrongRevision = archive;
    wrongRevision.time = time::deepTimeBoundary(1, 16).value();
    auto wrongDayTime = archive;
    auto wrongDayFields = std::make_shared<world::MaterialFields>(**fields);
    wrongDayFields->revision = 17;
    wrongDayTime.matter = std::move(wrongDayFields);
    const auto dayStart = time::enterDayTime(time::deepTimeBoundary(16, 16).value()).value();
    wrongDayTime.time = time::prepareDayTimeSample(dayStart, time::ExactSeconds{1, 128}).value().after;
    auto exhaustedIdentity = archive;
    exhaustedIdentity.metadata.originRunIdentity = std::numeric_limits<std::uint64_t>::max();

    const std::array rejected{
        rejects(missingInitializationVersion, "Missing planet initialization version"),
        rejects(wrongLayer, "Invalid S09 layer 4 reference at point 20"),
        rejects(wrongLayerBand, "S09 layer 2 reference at point 20 disagrees with its S08 support"),
        rejects(wrongResolution, "Unsupported surface refinement"),
        rejects(overlapping, "material interiors overlap"),
        rejects(degenerate, "zero, unresolvable or non-finite material volume"),
        rejects(wrongRevision, "Matter revision precedes"),
        rejects(wrongDayTime, "Matter revision and S03 elapsed time disagree"),
        rejects(exhaustedIdentity, "Planet run identity exhausted", exhaustedIdentity.metadata.originRunIdentity),
        rejects(archive, "S04 shell 0"),
    };
    const bool accepted = std::ranges::all_of(rejected, std::identity{});
    if (accepted) {
        std::puts("S09g | split with shared contact and gap; invalid layer, resolution, overlap, geometry, clock, "
                  "identity and S04 energy");
    }
    return accepted;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09g restoration failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
