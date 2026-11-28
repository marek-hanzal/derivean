// Metres after which each noise repeats. Broad shapes (storm cells, sheets) share one field through all bands so
// a tower stays in one piece; small shapes have one per band, low to high. The small repeats are whole multiples
// of the detail repeat, which lets detail reuse their offsets.
export const BroadRepeat = 120000;
export const SmallRepeats = [7200, 5400, 3600] as const;
export const DetailRepeat = 450;
// Natural jet-stream elongation for feathery cirrus wisps & fallstreaks (kept moderate so bands curve organically).
export const StreakStretch = 2.3;
