// The march's budget. Steps lengthen with distance, so a ray spends its samples where a pixel can show them.
export const MarchSteps = 64;
// Shortest step in metres through each band, low to high (tight enough that thin Band 2 cirrus never flickers).
export const StepLengths = [55, 95, 130] as const;
// Share of the distance travelled a step is at least.
export const StepGrowth = 0.028;
// How much longer a step through clear air is inside an active cloud cell (empty cells use 3.0x stride).
export const ClearStride = 1.35;
// Metres within which fine 3D Worley wisps are sculpted (fades smoothly 9.5-14.5 km; 2nd octave fades 2.8-6.0 km).
export const WispReach = 14500;
// First of the four growing steps towards the sun, per band.
export const SunSteps = [54, 96, 150] as const;
// Share of the screen's width and height the full-grid march runs at (uniform half-res, zero checkerboard flicker).
export const MarchScale = 0.5;
// Share of the accumulated picture a frame keeps where it can be found again (averages ~14 frames of white-noise dither).
export const Persistence = 0.93;
// The clouds' own atmospheric aerial fade with distance (altitude-thinned exponential extinction).
export const HazeDepth = 1.65;
