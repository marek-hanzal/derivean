// Calendar seconds per second of play the clock can run at: held, real time, a minute, an hour and a day a second.
export const ClockRates = [0, 1, 60, 3600, 86400] as const;

export const DaySeconds = 86400;
// One quarter of a tropical year (365.24219 d / 4) so four "+1 season" skips return to the same season without drift.
export const SeasonSeconds = (365.24219 * DaySeconds) / 4;
