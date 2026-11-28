// Sides in metres of the maps of cloud shadows around the eye, near and far, their resolution, and how often they
// are redrawn. The near map (512² @ 14 km ≈ 27 m/texel + 4-tap PCF) redraws every frame so moving shadows glide
// smoothly at full frame rate without 5 Hz hopping; the far map (512² @ 96 km) refreshes smoothly at ~20 Hz.
export const ShadowSpans = [14000, 96000] as const;
export const ShadowSize = 512;
export const ShadowMs = [16, 150] as const;

// How much direct sunlight comes out below cloud (fn/sunThrough): cumulus and storm towers block 90-97% of the
// collimated direct beam while thin cirrus veils stay translucent.
export const LeastThrough = 0.03;
export const ForwardShare = 0.14;
export const ForwardThinning = 0.42;
export const ShadowDepthGain = 1.35;
