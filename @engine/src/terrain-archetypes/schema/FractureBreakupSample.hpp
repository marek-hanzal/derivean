#pragma once

namespace derivean::engine::terrainArchetypes {

// Output of Pass 4 (FractureAndBlockBreakup3D): carved blocky 3D signed distance and active fracture proximity [0..1].
struct FractureBreakupSample {
    double fracturedSignedDistanceMeters = 0.0;
    float fractureProximity = 0.0f;

    bool operator==(const FractureBreakupSample&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
