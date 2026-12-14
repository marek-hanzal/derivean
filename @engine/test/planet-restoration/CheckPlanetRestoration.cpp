#include "planet-restoration/CheckPlanetRestoration.hpp"
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <array>
#include <cstdio>
#include <limits>
#include <string_view>

namespace derivean::engine::test {
namespace {
bool rejects(const planetArchive::Archive& archive, std::string_view expectedReason, std::uint64_t identity = 2) {
    const auto bytes = planetArchive::encodeArchive(archive);
    if (!bytes) {
        std::fprintf(stderr, "S09a restore fixture failed | %s\n", bytes.error().c_str());
        return false;
    }
    const auto result = planetRestoration::decode(*bytes, identity);
    if (result || !result.error().contains(expectedReason)) {
        std::fprintf(stderr, "S09a restore expected '%.*s' | got %s\n", static_cast<int>(expectedReason.size()),
                     expectedReason.data(), result ? "successful publication candidate" : result.error().c_str());
        return false;
    }
    return true;
}
} // namespace

bool checkPlanetRestoration() {
    namespace time = simulation::time;
    const std::array components{world::ComponentMass{simulation::thermodynamics::ironComponent, 8e18}};
    // Positive finite S01 inventory at 8000 kg/m³, but 10^18 J/kg far exceeds the S04 energy range.
    const simulation::hydrostatic::GeometryLayer shell{components, 1e15, 8e36};
    const std::array shells{shell, shell, shell, shell};
    const auto geometry = simulation::hydrostatic::buildHydrostaticGeometry(shells, 0, 0);
    if (!geometry) {
        std::fprintf(stderr, "S09a restore geometry fixture failed | %s\n", geometry.error().reason.c_str());
        return false;
    }
    const auto fields = world::assembleMaterialFields(geometry->points, 1);
    if (!fields) {
        std::fprintf(stderr, "S09a restore inventory fixture failed | %s\n", fields.error().c_str());
        return false;
    }
    const planetArchive::Archive archive{
        {1, 42, 1, 0}, *fields, time::deepTimeBoundary(0, 16).value(), geometry->layerByPoint, {}};
    auto wrongLayer = archive;
    wrongLayer.layerByPoint[20] = 2;
    auto wrongResolution = archive;
    wrongResolution.metadata.surfaceRefinements = 1;
    auto wrongRevision = archive;
    wrongRevision.time = time::deepTimeBoundary(1, 16).value();
    auto exhaustedIdentity = archive;
    exhaustedIdentity.metadata.originRunIdentity = std::numeric_limits<std::uint64_t>::max();

    const bool accepted =
        rejects(wrongLayer, "Invalid shell 1 reference") && rejects(wrongResolution, "requires 800 S01 points") &&
        rejects(wrongRevision, "Matter revision precedes") &&
        rejects(exhaustedIdentity, "Planet run identity exhausted", exhaustedIdentity.metadata.originRunIdentity) &&
        rejects(archive, "S04 shell 0");
    if (accepted) {
        std::puts("S09a | restoration rejects wrong layer, resolution, revision, exhausted identity and S04 energy");
    }
    return accepted;
}
} // namespace derivean::engine::test
