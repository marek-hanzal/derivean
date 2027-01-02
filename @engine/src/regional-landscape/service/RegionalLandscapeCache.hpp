#pragma once

#include "mesoscale-incision/schema/StratifiedHorizonProfile.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "regional-landscape/schema/MesoscaleStratifiedSample.hpp"
#include "regional-landscape/schema/RegionalLandscapeQueryContext.hpp"
#include "regional-landscape/schema/RegionalLandscapeSample.hpp"
#include "stratigraphic-subgrid/schema/ParentColumnNormalizationScaleTable.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>

namespace derivean::engine::regionalLandscape {

struct RegionalLandscapeCacheConfiguration {
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> grid;
    std::shared_ptr<const simulation::planetColumns::PlanetColumns> sourceColumns;
    double planetRadiusMeters = 6'371'000.0;
    std::uint64_t planetSeed = 0U;
    std::size_t maximumCachedActiveTiles = 384U;
};

struct RegionalLandscapeCacheStatistics {
    std::uint64_t cacheHits = 0U;
    std::uint64_t cacheMisses = 0U;
    std::uint64_t uniformZeroTilesSolved = 0U;
    std::uint64_t activeTilesSolved = 0U;
    std::size_t residentActiveTileCount = 0U;
    double lastActiveTileSolveMilliseconds = 0.0;
};

// Thread-safe, bit-exact deterministic LRU tile cache for the Regional Physical Landscape Solver.
// Holds only immutable non-cyclic handles to VoronoiSphereGrid and PlanetColumns so AuthoritativeCrustalReliefData
// weak-pointer expiry remains immediate when released.
class RegionalLandscapeCache {
  public:
    explicit RegionalLandscapeCache(RegionalLandscapeCacheConfiguration configuration);
    ~RegionalLandscapeCache();

    RegionalLandscapeCache(const RegionalLandscapeCache&) = delete;
    RegionalLandscapeCache& operator=(const RegionalLandscapeCache&) = delete;
    RegionalLandscapeCache(RegionalLandscapeCache&&) = delete;
    RegionalLandscapeCache& operator=(RegionalLandscapeCache&&) = delete;

    [[nodiscard]] bool isValid() const noexcept;
    [[nodiscard]] std::uint32_t tilesPerCubeFace() const noexcept;
    [[nodiscard]] double approximateNodeSpacingMeters() const noexcept;

    [[nodiscard]] RegionalLandscapeSample sample(const glm::dvec3& unitDirection,
                                                 const RegionalLandscapeQueryContext& context) const;

    [[nodiscard]] MesoscaleStratifiedSample sampleMesoscaleStratified(
        const glm::dvec3& unitDirection, const RegionalLandscapeQueryContext& context) const;

    // Returns a pointer-stable cached parent-column normalization table owned by this RegionalLandscapeCache instance
    // for its entire lifetime (zero std::shared_ptr refcount traffic on hot sampling paths).
    [[nodiscard]] const stratigraphicSubgrid::ParentColumnNormalizationScaleTable* acquireColumnNormalizationScaleTable(
        std::uint32_t parentColumnIndex) const;

    // Evaluates the planet-anchored #572/#573 stratigraphic horizon stack at unitDirection without triggering a
    // mesoscale tile solve (used by Band B shell compilation to match Band A horizon elevations across tile seams).
    [[nodiscard]] bool sampleAuthoritativeHorizonProfile(const glm::dvec3& unitDirection,
                                                         mesoscaleIncision::StratifiedHorizonProfile& profileOut,
                                                         double& macroReferenceElevationMetersOut) const;

    [[nodiscard]] RegionalLandscapeCacheStatistics statistics() const noexcept;
    [[nodiscard]] RegionalLandscapeCacheStatistics mesoscaleStatistics() const noexcept;

  private:
    struct Implementation;
    std::unique_ptr<Implementation> implementation_;
};

} // namespace derivean::engine::regionalLandscape
