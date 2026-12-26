#pragma once

namespace derivean::render::world {

struct AppliedMagmaCrustVertexSummary {
    float moltenPlateWeight = 0.0f;
    float bulkTemperatureKelvin = 0.0f;
    bool overriddenByLiveSurfaceEdit = false;
};

} // namespace derivean::render::world
