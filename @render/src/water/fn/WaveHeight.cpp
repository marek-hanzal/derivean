#include "water/fn/WaveHeight.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::render {
namespace {

constexpr double kTwoPi = 6.28318530717958647692;

} // namespace

void updateWaterAndUnderwater(UnderwaterState& state, const derivean::Frame& frame,
                              const derivean::water::WaterFlowGrid* flowGrid,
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
    outWave.stats = glm::vec4(float(wf.significantHeight), float(std::max(1.5, wf.dominantPeriod)),
                              float(wf.rainIntensity), float(nImp));
    // Match SphereQuery.cpp airHeight = max(ground, waterSurface) so submerged deep-ocean seabeds never lapse-freeze warm lakes.
    double refAirElev = frame.ground.value_or(frame.eye[1] - 1.62);
    if (frame.waterLevel) refAirElev = std::max(refAirElev, *frame.waterLevel);
    const float refGroundY = float(refAirElev);
    const float airTempC = std::isfinite(frame.weather.temperature) ? float(frame.weather.temperature) : 15.0f;
    const float snowDust = float(std::clamp(frame.weather.snowpack / 20.0, 0.0, 1.0));
    outWave.absorption = glm::vec4(float(wf.absorption[0]), float(wf.absorption[1]), float(wf.absorption[2]), refGroundY);
    outWave.scatter = glm::vec4(float(wf.scatter[0]), float(wf.scatter[1]), float(wf.scatter[2]), 0.0f);
    outWave.freshAbsorption = glm::vec4(float(wf.freshAbsorption[0]), float(wf.freshAbsorption[1]), float(wf.freshAbsorption[2]), airTempC);
    outWave.freshScatter = glm::vec4(float(wf.freshScatter[0]), float(wf.freshScatter[1]), float(wf.freshScatter[2]), snowDust);
    outWave.camFwdNear = glm::vec4(cam.forward, cam.nearPlane);
    outWave.screenInv = glm::vec4(1.0f / float(std::max(width, 1u)), 1.0f / float(std::max(height, 1u)),
                                  cam.tanHalfFovY * cam.aspect, cam.tanHalfFovY);
    const bool flowValid = flowGrid && flowGrid->size > 0
        && flowGrid->bedDepth.size() == size_t(flowGrid->size) * size_t(flowGrid->size);
    const float flowSpan = flowValid ? float(flowGrid->cell * double(flowGrid->size)) : 512.0f;
    outWave.flowGrid = glm::vec4(
        flowValid ? float(flowGrid->originX) : 0.0f,
        flowValid ? float(flowGrid->originZ) : 0.0f,
        flowValid ? (1.0f / std::max(flowSpan, 1.0f)) : 0.0f,
        0.0f);
    outWave.flowMeta = glm::vec4(
        flowValid ? float(flowGrid->size) : float(derivean::water::WaterFlowGridSize),
        flowValid ? 1.0f : 0.0f,
        float(wf.fetchMeters),
        float(std::clamp(wf.freshwaterIce, 0.0, 1.0)));

    for (size_t k = 0; k < std::min<size_t>(wf.components.size(), outWave.comps.size()); ++k) {
        const auto& c = wf.components[k];
        const float kw = (c.wavelength > 1e-3) ? float(kTwoPi / c.wavelength) : 0.0f;
        outWave.comps[k].dirAmpK = glm::vec4(float(c.dirX), float(c.dirZ), float(c.amplitude), kw);
        outWave.comps[k].speedPhase = glm::vec4(float(c.speed), float(c.phase), 0.0f, 0.0f);
    }
    for (size_t j = 0; j < nImp; ++j) {
        const auto& imp = wf.impulses[j];
        outWave.impulses[j].origTimeAmp = glm::vec4(float(imp.origin.x), float(imp.origin.z),
                                                    float(imp.startTime), float(imp.amplitude));
        outWave.impulses[j].wlSpdDamp = glm::vec4(float(imp.wavelength), float(imp.speed),
                                                  float(imp.damping), float(imp.kind));
    }
    const size_t tsunamiCount = std::min(wf.tsunamis.size(), outWave.tsunamis.size());
    outWave.tsunamiOrigin = glm::vec4(float(frame.eye[0]), float(frame.eye[2]), float(tsunamiCount), 0.0f);
    for (size_t i = 0; i < tsunamiCount; ++i) {
        const auto& wave = wf.tsunamis[i];
        outWave.tsunamis[i].pulse = glm::vec4(float(wave.age), float(wave.period), float(wave.amplitude), float(wave.depth));
        outWave.tsunamis[i].slowness = glm::vec4(float(wave.slownessX), float(wave.slownessZ), 0.0f, 0.0f);
    }
    if (frame.voxelWaveActive) {
        const float span = float(std::max(1.0, frame.voxelWaveBounds[1] - frame.voxelWaveBounds[0]));
        outWave.voxelWaveBox = glm::vec4(
            float(frame.voxelWaveBounds[0]),
            float(frame.voxelWaveBounds[2]),
            1.0f / span,
            1.0f);
    } else {
        outWave.voxelWaveBox = glm::vec4(0.0f);
    }
    if (frame.outerWaveActive) {
        const float span = float(std::max(1.0, frame.outerWaveBounds[1] - frame.outerWaveBounds[0]));
        outWave.outerWaveBox = glm::vec4(
            float(frame.outerWaveBounds[0]),
            float(frame.outerWaveBounds[2]),
            1.0f / span,
            1.0f);
    } else {
        outWave.outerWaveBox = glm::vec4(0.0f);
    }
    // The engine already sampled its surface at the eye column, including
    // local bed depth and impulses. Use it for the dive/emerge transition.
    const bool hasGround = frame.ground.has_value();
    const double groundY = frame.ground.value_or(wf.seaLevel - 80.0);
    const double oceanBaseY = wf.seaLevel + wf.tideHeight;
    const double bedDepthAtEye = oceanBaseY - groundY;
    const bool overOcean = hasOcean && frame.overOcean;
    const double oceanSurfY = overOcean ? frame.waterLevel.value_or(-1e9) : -1e9;
    const double lakeSurfY = (frame.waterLevel.has_value() && !overOcean) ? *frame.waterLevel : -1e9;
    const bool standingOnFrozenLake = !overOcean && wf.freshwaterIceThicknessM >= 0.10
        && lakeSurfY > -1e8 && frame.eye[1] >= lakeSurfY;
    const double effectiveLakeY = standingOnFrozenLake ? -1e9 : lakeSurfY;
    // `frame.waterDepth` is sampled at player feet (`eye.y - (PlayerEyeHeight - 0.035)`), while
    // `frame.eyeWaterDepth` directly measures voxel water above the camera lens (even when feet are dry).
    constexpr double kFeetBelowEye = 1.62 - 0.035;
    const double feetVoxelSurfY = (frame.waterDepth.has_value() && *frame.waterDepth > 0.005f)
        ? ((frame.eye[1] - kFeetBelowEye) + double(*frame.waterDepth))
        : -1e9;
    const double eyeVoxelSurfY = (frame.eyeWaterDepth.has_value() && *frame.eyeWaterDepth > 0.005f)
        ? (frame.eye[1] + double(*frame.eyeWaterDepth))
        : -1e9;
    const double voxelSurfY = std::max(feetVoxelSurfY, eyeVoxelSurfY);
    const double flatSurfY = std::max(effectiveLakeY, voxelSurfY);

    const double oceanEyeDepth = oceanSurfY - frame.eye[1];
    const double flatEyeDepth = flatSurfY - frame.eye[1];
    const float eyeDepth = float(std::max(oceanEyeDepth, flatEyeDepth));

    // Determine waterMode: 0 = dry high air, 1 = near/below ocean 3D waterline, 2 = inland lake or flat voxel pool.
    const float maxCrestMargin = std::max(1.2f, float(wf.significantHeight) * 1.35f + 0.65f);
    int mode = 0;
    // A tsunami can submerge the camera above the wind-wave crest estimate.
    if (overOcean && frame.eye[1] < std::max(oceanSurfY + 0.35, oceanBaseY + double(maxCrestMargin))) {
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
    const bool salineView = mode == 1 || (frame.overMarinePool && lakeSurfY >= voxelSurfY);
    outUw.shoreInfo = glm::vec4(float(bedDepthAtEye), salineView ? 1.0f : 0.0f, 0.0f, hasGround ? 1.0f : 0.0f);
    const float auNight = std::clamp((-sky.sunDirAndEclipse.y + 0.04f) / 0.16f, 0.0f, 1.0f);
    outUw.auroraUnder = glm::vec4(0.10f, 0.72f, 0.42f, sky.auroraParams.w * auNight * 0.45f);
}

} // namespace derivean::render
