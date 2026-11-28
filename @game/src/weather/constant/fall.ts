// How rain, snow, ground-splash spray, and swirling desert dust-storm particles are drawn.
// Rates come strictly from the C++ atmosphere; these describe optical shape, speed, and wind turbulence.
export interface Fall {
  // Most particles drawn at once in the wrapping volume around the eye.
  drops: number;
  // Rate at which full density is reached (mm/h for rain/snow, 0..1 intensity for splash/dust).
  heaviest: number;
  // Metres per second vertical drift (positive = falls down, negative = rises gently).
  speed: number;
  // Seconds of shutter streak smeared along velocity (0 for soft round/wispy motes).
  trail: number;
  // Base width in metres.
  width: number;
  // Metres of turbulent lateral gust wander.
  sway: number;
  // Base opacity multiplier.
  opacity: number;
  // Wrapping cube side length in metres.
  box: number;
  // 0 = backlit optical rain streak, 1 = soft crystalline snow, 2 = ground splash mist, 3 = swirling dust/sand mote.
  style: 0 | 1 | 2 | 3;
}

export const Rain: Fall = {
  drops: 15000, heaviest: 24, speed: 12.5, trail: 0.022, width: 0.0055, sway: 0.16, opacity: 0.34, box: 34, style: 0,
};
export const RainSplash: Fall = {
  drops: 4500, heaviest: 1.0, speed: -0.65, trail: 0.0, width: 0.28, sway: 0.45, opacity: 0.18, box: 26, style: 2,
};
export const Snow: Fall = {
  drops: 8000, heaviest: 6, speed: 1.35, trail: 0.004, width: 0.015, sway: 0.32, opacity: 0.82, box: 32, style: 1,
};
export const DustStorm: Fall = {
  drops: 9000, heaviest: 1.0, speed: 0.45, trail: 0.018, width: 0.16, sway: 0.85, opacity: 0.28, box: 36, style: 3,
};

// Metres below the simulated ground at which the eye is taken to be under cover (cave/tunnel).
export const Shelter = 3;
