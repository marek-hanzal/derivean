// The march's budget. Steps lengthen with distance, so a ray spends its samples where a pixel can show them.
export const MarchSteps = 56;
// Shortest step in metres through each band, low to high (tight enough that thin Band 2 cirrus never flickers).
export const StepLengths = [55, 95, 130] as const;
// Share of the distance travelled a step is at least.
export const StepGrowth = 0.036;
// How much longer a step through clear air is (safe stride prevents leaping over thin altocumulus/cirrus puffs).
export const ClearStride = 1.65;
// Metres within which fine 3D Worley wisps are sculpted (fades smoothly 12.5-19 km; 2nd octave fades 4.5-8.5 km).
export const WispReach = 19000;
// First of the four growing steps towards the sun, per band.
export const SunSteps = [54, 96, 150] as const;
// Share of the screen's width and height the full-grid march runs at (uniform half-res, zero checkerboard flicker).
export const MarchScale = 0.5;
// Share of the accumulated picture a frame keeps where it can be found again (averages ~14 frames of white-noise dither).
export const Persistence = 0.93;
// The clouds' own atmospheric aerial fade with distance (altitude-thinned exponential extinction).
export const HazeDepth = 1.65;
