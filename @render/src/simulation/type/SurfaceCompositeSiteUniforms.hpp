#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::simulation {

// 16-byte aligned uniform block matching SurfaceCompositePersistentSite.comp.slang (#113).
struct alignas(16) SurfaceCompositeSiteUniforms {
    glm::vec4 domainSpacingsMeters{0.125f, 1.0f, 8.0f, 64.0f};
    glm::vec4 domainReferenceDepthsMeters{4.0f, 16.0f, 64.0f, 256.0f};
    glm::vec4 activeRemainderEastMeters{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 activeRemainderNorthMeters{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = site center projected into active anchor East-North-Up unit sphere, w = compositeRadiusMeters
    glm::vec4 siteCenterActiveEastNorthUpAndRadiusMeters{0.0f, 0.0f, 1.0f, 0.0f};
    // 3x3 orthogonal rotation mapping active-anchor East-North-Up unit vectors into canonical site-anchor frame.
    // Row 0 = siteEast in active frame, Row 1 = siteNorth in active frame, Row 2 = siteUp in active frame.
    glm::vec4 activeToSiteRowEastAndPlanetRadius{1.0f, 0.0f, 0.0f, 6371000.0f};
    glm::vec4 activeToSiteRowNorthAndDomainMask{0.0f, 1.0f, 0.0f, 15.0f};
    glm::vec4 activeToSiteRowUpAndUnused{0.0f, 0.0f, 1.0f, 0.0f};
};
static_assert(sizeof(SurfaceCompositeSiteUniforms) == 128U);

} // namespace derivean::render::simulation
