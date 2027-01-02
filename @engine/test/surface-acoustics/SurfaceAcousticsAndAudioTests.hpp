#pragma once

namespace derivean::engine::test {

[[nodiscard]] bool checkSurfaceOcclusion();
[[nodiscard]] bool checkAcousticRayTracingAndDoppler();
[[nodiscard]] bool checkProceduralPhysicalAudio();

[[nodiscard]] inline bool checkSurfaceAcousticsAndAudio() {
    return checkSurfaceOcclusion() && checkAcousticRayTracingAndDoppler() && checkProceduralPhysicalAudio();
}

} // namespace derivean::engine::test
