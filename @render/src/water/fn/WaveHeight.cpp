#include "water/fn/WaveHeight.hpp"
#include "water/fn/WaterFlow.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::render {
namespace {

constexpr double kTwoPi = 6.28318530717958647692;

double waveFract(double x) { return x - std::floor(x); }

double waveHash(double px, double pz) {
    const double qx = waveFract(px * 127.1);
    const double qz = waveFract(pz * 311.7);
    const double d = qx * (qx + 34.5) + qz * (qz + 34.5);
    return waveFract((qx + d) * (qz + d));
}

double waveNoise(double px, double pz) {
    const double ix = std::floor(px);
    const double iz = std::floor(pz);
    const double fx = px - ix;
    const double fz = pz - iz;
    const double ux = fx * fx * (3.0 - 2.0 * fx);
    const double uz = fz * fz * (3.0 - 2.0 * fz);
    const double a = waveHash(ix, iz);
    const double b = waveHash(ix + 1.0, iz);
    const double c = waveHash(ix, iz + 1.0);
    const double d = waveHash(ix + 1.0, iz + 1.0);
    return (a + (b - a) * ux) + ((c + (d - c) * ux) - (a + (b - a) * ux)) * uz;
}

double smoothstepD(double a, double b, double x) {
    const double t = std::clamp((x - a) / (b - a), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

} // namespace

double evalOceanSurfaceHeightCpu(const derivean::WaveFrame& waves, double worldX, double worldZ,
                                 double groundY, bool hasGround) {
    const double t = waves.time;
    // `waves.tideHeight` already includes `barometricSurge` (see `Waves.cpp`: tideHeight = astroTide + barometricSurge).
    const double baseH = waves.seaLevel + waves.tideHeight;
    double depthDamp = 1.0;
    double maxAmp = 1e6;
    double impShoal = 1.0;
    if (hasGround) {
        const double bedDepth = baseH - groundY;
        const double d = std::max(0.02, bedDepth);
        depthDamp = smoothstepD(-0.75, 5.5, bedDepth) * 0.88 + smoothstepD(-0.85, 0.35, bedDepth) * 0.12;
        maxAmp = 0.44 * std::max(0.20, d);
        impShoal = 1.0 + 0.45 * std::exp(-d * 0.35);
    }

    double dispX = 0.0, dispZ = 0.0;
    for (size_t i = 0; i < waves.components.size(); ++i) {
        const auto& c = waves.components[i];
        if (c.amplitude <= 1e-5 || c.wavelength <= 1e-3) continue;
        const double k = kTwoPi / c.wavelength;
        const double perpX = -c.dirZ;
        const double perpZ = c.dirX;
        const double along = c.dirX * worldX + c.dirZ * worldZ;
        const double across = perpX * worldX + perpZ * worldZ;
        const double cellX = along * k * 0.16 - t * c.speed * k * 0.08 + double(i) * 3.7;
        const double cellY = across * k * 0.34 + double(i) * 5.3;
        const double localBend = (waveNoise(cellX * 1.15, cellY * 1.15) - 0.5) * 3.4
                               + (waveNoise(cellX * 0.52 + 9.1, cellY * 0.52 + 4.3) - 0.5) * 2.2;
        const double groupEnv = 0.28 + 1.22 * waveNoise(cellX, cellY);
        const double amp = std::min(c.amplitude * depthDamp * groupEnv, maxAmp);
        const double q = c.steepness / std::max(1.0, k * amp * 6.0);
        const double theta = k * (along - c.speed * t) + c.phase + localBend;
        const double shift = q * amp * std::cos(theta);
        dispX += c.dirX * shift;
        dispZ += c.dirZ * shift;
    }

    const double p0x = worldX - dispX;
    const double p0z = worldZ - dispZ;
    double h = baseH;
    for (size_t i = 0; i < waves.components.size(); ++i) {
        const auto& c = waves.components[i];
        if (c.amplitude <= 1e-5 || c.wavelength <= 1e-3) continue;
        const double k = kTwoPi / c.wavelength;
        const double perpX = -c.dirZ;
        const double perpZ = c.dirX;
        const double along = c.dirX * p0x + c.dirZ * p0z;
        const double across = perpX * p0x + perpZ * p0z;
        const double cellX = along * k * 0.16 - t * c.speed * k * 0.08 + double(i) * 3.7;
        const double cellY = across * k * 0.34 + double(i) * 5.3;
        const double localBend = (waveNoise(cellX * 1.15, cellY * 1.15) - 0.5) * 3.4
                               + (waveNoise(cellX * 0.52 + 9.1, cellY * 0.52 + 4.3) - 0.5) * 2.2;
        const double groupEnv = 0.28 + 1.22 * waveNoise(cellX, cellY);
        const double amp = std::min(c.amplitude * depthDamp * groupEnv, maxAmp);
        const double theta = k * (along - c.speed * t) + c.phase + localBend;
        h += amp * (std::exp(std::sin(theta) - 1.0) - 0.48) * 1.45;
    }

    const size_t nImp = std::min<size_t>(waves.impulses.size(), 8u);
    for (size_t j = 0; j < nImp; ++j) {
        const auto& imp = waves.impulses[j];
        const double age = t - imp.startTime;
        if (age < 0.0) continue;
        const double r = std::hypot(worldX - imp.origin.x, worldZ - imp.origin.z);
        const double wl = std::max(1.0, imp.wavelength);
        const double front = imp.speed * age;
        const double sigma = std::max(wl * 0.85, 3.0 + 0.14 * front);
        const double delta = r - front;
        if (std::abs(delta) > 3.5 * sigma) continue;
        const double refR = std::max(3.0, wl * 0.5);
        const double env = imp.amplitude * impShoal * std::exp(-imp.damping * r)
                         / std::sqrt(1.0 + r / refR) * std::exp(-(delta * delta) / (2.0 * sigma * sigma));
        h += env * std::cos((kTwoPi / wl) * delta);
    }
    if (!waves.vortices.empty()) {
        double vDrop = 0.0, vVx = 0.0, vVz = 0.0, vPull = 0.0;
        derivean::sim::evalVorticesAt(waves.vortices, worldX, worldZ, vDrop, vVx, vVz, vPull);
        h -= vDrop;
    }
    return h;
}

void updateWaterAndUnderwater(UnderwaterState& state, const derivean::Frame& frame,
                              const derivean::sim::WaterFlowGrid* flowGrid,
                              const CameraMatrices& cam, const SkyUniforms& sky,
                              float dt, uint32_t width, uint32_t height,
                              WaveUniforms& outWave, UnderwaterUniforms& outUw) {
    const auto& wf = frame.waves;
    const float tide = float(wf.tideHeight);
    const float seaLevel = float(wf.seaLevel);
    const bool hasOcean = wf.seaLevel > -50000.0;

    outWave = {};
    outWave.meta = glm::vec4(float(wf.time), tide, float(wf.windSpeed), seaLevel);
    const size_t nImp = std::min<size_t>(wf.impulses.size(), outWave.impulses.size());
    const size_t nVort = std::min<size_t>(wf.vortices.size(), outWave.vortices.size());
    outWave.stats = glm::vec4(float(wf.significantHeight), float(std::max(1.5, wf.dominantPeriod)),
                              float(wf.rainIntensity), float(nImp));
    outWave.absorption = glm::vec4(float(wf.absorption[0]), float(wf.absorption[1]), float(wf.absorption[2]), 0.0f);
    outWave.scatter = glm::vec4(float(wf.scatter[0]), float(wf.scatter[1]), float(wf.scatter[2]), 0.0f);
    outWave.camFwdNear = glm::vec4(cam.forward, cam.nearPlane);
    outWave.screenInv = glm::vec4(1.0f / float(std::max(width, 1u)), 1.0f / float(std::max(height, 1u)),
                                  float(std::max(width, 1u)), float(std::max(height, 1u)));
    const bool flowValid = flowGrid && flowGrid->size > 0
        && flowGrid->bedDepth.size() == size_t(flowGrid->size) * size_t(flowGrid->size);
    const float flowSpan = flowValid ? float(flowGrid->cell * double(flowGrid->size)) : 512.0f;
    outWave.flowGrid = glm::vec4(
        flowValid ? float(flowGrid->originX) : 0.0f,
        flowValid ? float(flowGrid->originZ) : 0.0f,
        flowValid ? (1.0f / std::max(flowSpan, 1.0f)) : 0.0f,
        float(nVort));
    outWave.flowMeta = glm::vec4(
        flowValid ? float(flowGrid->size) : float(derivean::sim::WaterFlowGridSize),
        flowValid ? 1.0f : 0.0f,
        float(wf.fetchMeters),
        0.0f);

    for (size_t k = 0; k < std::min<size_t>(wf.components.size(), outWave.comps.size()); ++k) {
        const auto& c = wf.components[k];
        const float kw = (c.wavelength > 1e-3) ? float(kTwoPi / c.wavelength) : 0.0f;
        outWave.comps[k].dirAmpK = glm::vec4(float(c.dirX), float(c.dirZ), float(c.amplitude), kw);
        outWave.comps[k].spdSteepPh = glm::vec4(float(c.speed), float(c.steepness), float(c.phase), 0.0f);
    }
    for (size_t j = 0; j < nImp; ++j) {
        const auto& imp = wf.impulses[j];
        outWave.impulses[j].origTimeAmp = glm::vec4(float(imp.origin.x), float(imp.origin.z),
                                                    float(imp.startTime), float(imp.amplitude));
        outWave.impulses[j].wlSpdDamp = glm::vec4(float(imp.wavelength), float(imp.speed),
                                                  float(imp.damping), float(imp.kind));
    }
    for (size_t v = 0; v < nVort; ++v) {
        const auto& vt = wf.vortices[v];
        outWave.vortices[v].posRadGamma = glm::vec4(float(vt.x), float(vt.z),
                                                    float(std::max(1.5, vt.coreRadius)), float(vt.circulation));
        outWave.vortices[v].depSucKind = glm::vec4(float(vt.depression), float(vt.suction),
                                                   float(uint8_t(vt.kind)), 1.0f);
    }

    // Evaluate instantaneous ocean surface height + inland lakes + voxel pools at the camera eye.
    // Gate ocean strictly on authoritative `frame.overOcean` so dry sub-0 basins & caves never trigger underwater,
    // and large storm waves / spring tides / maelstroms never misclassify open ocean as a flat lake!
    const bool hasGround = frame.ground.has_value();
    const double groundY = frame.ground.value_or(wf.seaLevel - 80.0);
    const double oceanBaseY = wf.seaLevel + wf.tideHeight;
    const double bedDepthAtEye = oceanBaseY - groundY;
    const bool overOcean = hasOcean && frame.overOcean;
    const double oceanSurfY = overOcean
        ? evalOceanSurfaceHeightCpu(wf, frame.eye[0], frame.eye[2], groundY, hasGround)
        : -1e9;
    const double lakeSurfY = (frame.waterLevel.has_value() && !overOcean) ? *frame.waterLevel : -1e9;
    // `frame.waterDepth` is sampled at player feet (`eye.y - (PlayerEyeHeight - 0.035)`), not eye level!
    constexpr double kFeetBelowEye = 1.62 - 0.035;
    const double voxelSurfY = (frame.waterDepth.has_value() && *frame.waterDepth > 0.005f)
        ? ((frame.eye[1] - kFeetBelowEye) + double(*frame.waterDepth))
        : -1e9;
    const double flatSurfY = std::max(lakeSurfY, voxelSurfY);

    const double oceanEyeDepth = oceanSurfY - frame.eye[1];
    const double flatEyeDepth = flatSurfY - frame.eye[1];
    const float eyeDepth = float(std::max(oceanEyeDepth, flatEyeDepth));

    // Determine waterMode: 0 = dry high air, 1 = near/below ocean 3D waterline, 2 = inland lake or flat voxel pool.
    const float maxCrestMargin = std::max(1.2f, float(wf.significantHeight) * 1.35f + 0.65f);
    int mode = 0;
    if (overOcean && (frame.eye[1] < oceanBaseY + double(maxCrestMargin))) {
        mode = 1;
    } else if (flatEyeDepth > -0.35) {
        mode = 2;
    }

    const bool submerged = eyeDepth > 0.01f;
    const float clampedDt = std::clamp(dt, 0.0f, 0.1f);
    if (submerged && !state.wasSubmerged) {
        state.diveBlur = 1.0f;
        state.emergeBlur = 0.0f;
    } else if (!submerged && state.wasSubmerged) {
        state.emergeBlur = 1.0f;
        state.diveBlur = 0.0f;
    }
    state.diveBlur = std::max(0.0f, state.diveBlur - clampedDt / 0.55f);
    state.emergeBlur = std::max(0.0f, state.emergeBlur - clampedDt / 0.85f);
    state.eyeDepth = eyeDepth;
    state.waterMode = mode;
    state.wasSubmerged = submerged;

    outWave.origin = glm::vec4(float(cam.renderOrigin[0]), float(cam.renderOrigin[1]),
                               float(cam.renderOrigin[2]), eyeDepth);

    const float aspect = float(std::max(width, 1u)) / float(std::max(height, 1u));
    outUw = {};
    outUw.camRight = glm::vec4(cam.right, cam.tanHalfFovY * aspect);
    outUw.camUp = glm::vec4(cam.up, cam.tanHalfFovY);
    outUw.camFwd = glm::vec4(cam.forward, cam.nearPlane);
    outUw.eyeWorld = glm::vec4(float(frame.eye[0]), float(frame.eye[1]), float(frame.eye[2]), aspect);
    outUw.renderOrigin = glm::vec4(float(cam.renderOrigin[0]), float(cam.renderOrigin[1]),
                                   float(cam.renderOrigin[2]), 0.0f);
    outUw.waterMeta = glm::vec4(float(flatSurfY), eyeDepth, float(wf.time), float(mode));
    outUw.blurMeta = glm::vec4(state.diveBlur, state.emergeBlur, aspect, 1.0f);
    outUw.shoreInfo = glm::vec4(float(bedDepthAtEye), 0.0f, 0.0f, hasGround ? 1.0f : 0.0f);
    if (flowValid) {
        const auto fs = derivean::sim::sampleWaterFlow(*flowGrid, frame.eye[0], frame.eye[2]);
        if (fs.valid) {
            outUw.shoreInfo = glm::vec4(float(fs.bedDepth), float(fs.slopeX), float(fs.slopeZ), 1.0f);
        }
    }
    const float auNight = std::clamp((-sky.sunDirAndEclipse.y + 0.04f) / 0.16f, 0.0f, 1.0f);
    outUw.auroraUnder = glm::vec4(0.10f, 0.72f, 0.42f, sky.auroraParams.w * auNight * 0.45f);
}

} // namespace derivean::render
