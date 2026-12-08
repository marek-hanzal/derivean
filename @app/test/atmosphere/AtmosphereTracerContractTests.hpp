#pragma once

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::application::test {

bool verifyPlanetaryAtmosphereTracer385(const render::device::GraphicsDevice& graphicsDevice);
bool verifyFastPlanetaryAtmosphereTracer385(const render::device::GraphicsDevice& graphicsDevice);

namespace atmosphere {

bool verifyAtmosphereTracerPlumeConservation(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereTracerColumnSedimentation(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereTracerMixingRatioConsistency(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereTracerGasVacuumFront(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereTracerBeerLambertAttenuation(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereTracerDecayingJumpQuadrature(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereTracerSnapshotReload(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereTracerNullFenceRollback(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereTracerRejectionRollback(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereTracerMacroGuard(const render::device::GraphicsDevice& graphicsDevice);
bool verifyActiveAtmosphereTracerLiveFrameBenchmark(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereTracerPassPlanParity(const render::device::GraphicsDevice& graphicsDevice);

} // namespace atmosphere

} // namespace derivean::application::test
