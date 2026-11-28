import type { Frame } from "../../../contract/GameBridge";
import { select } from "../../dom/fn/select";
import { ClockRates, DaySeconds, SeasonSeconds } from "../constant/rates";
import { readRate, readZonedClock } from "../fn/readClock";
import { solarDaySecondsOf, zoneTransitionText, zonedClockAt } from "../fn/timeZone";
import type { WorldClock } from "./WorldClock";

const ToastDurationMs = 3200;
const PulseDurationMs = 1500;

function buildDialSvg(): string {
  let ticks = "";
  for (let h = 0; h < 24; h++) {
    // 12:00 (solar noon) at top (-90°), 18:00 (sunset) right (0°), 00:00 (midnight) bottom (+90°), 06:00 (dawn) left (180°).
    const ang = ((h - 12) / 24) * Math.PI * 2 - Math.PI * 0.5;
    const major = h % 6 === 0;
    const r0 = major ? 31 : h % 3 === 0 ? 34 : 36;
    const r1 = 40;
    const x0 = (50 + Math.cos(ang) * r0).toFixed(1);
    const y0 = (50 + Math.sin(ang) * r0).toFixed(1);
    const x1 = (50 + Math.cos(ang) * r1).toFixed(1);
    const y1 = (50 + Math.sin(ang) * r1).toFixed(1);
    const stroke = major ? "rgba(230,213,169,0.82)" : "rgba(255,255,255,0.28)";
    ticks += `<line x1="${x0}" y1="${y0}" x2="${x1}" y2="${y1}" stroke="${stroke}" stroke-width="${major ? 1.6 : 1}"/>`;
  }
  return `
    <svg viewBox="0 0 100 100" aria-hidden="true">
      <circle cx="50" cy="50" r="45" fill="rgba(12,17,26,0.9)" stroke="rgba(255,255,255,0.14)" stroke-width="1.2"/>
      <path d="M 8 50 A 42 42 0 0 1 92 50" fill="none" stroke="rgba(236,195,108,0.34)" stroke-width="4" stroke-linecap="round"/>
      <path d="M 92 50 A 42 42 0 0 1 8 50" fill="none" stroke="rgba(96,138,224,0.28)" stroke-width="4" stroke-linecap="round"/>
      ${ticks}
      <text x="50" y="25" text-anchor="middle" fill="rgba(236,204,132,0.86)" font-size="8.5" font-family="ui-monospace,monospace">12</text>
      <text x="77" y="53" text-anchor="middle" fill="rgba(226,231,236,0.62)" font-size="8" font-family="ui-monospace,monospace">18</text>
      <text x="50" y="81" text-anchor="middle" fill="rgba(136,170,235,0.82)" font-size="8.5" font-family="ui-monospace,monospace">00</text>
      <text x="23" y="53" text-anchor="middle" fill="rgba(226,231,236,0.62)" font-size="8" font-family="ui-monospace,monospace">06</text>
      <line data-dial="hand" x1="50" y1="50" x2="50" y2="18" stroke="#e6d5a9" stroke-width="2.2" stroke-linecap="round"/>
      <circle data-dial="knob" cx="50" cy="18" r="4.2" fill="#f6e3ad" stroke="#101418" stroke-width="1.2"/>
      <circle cx="50" cy="50" r="3.2" fill="#e6d5a9"/>
      <text data-dial="label" x="50" y="65" text-anchor="middle" fill="#f3f1ec" font-size="9.5" font-weight="600" font-family="ui-monospace,monospace">12h</text>
    </svg>
  `;
}

export interface ClockControlElements {
  dial: HTMLElement;
  date: HTMLElement;
  rates: HTMLElement;
  skips: HTMLElement;
}

// Mounts an interactive 24-hour analog solar dial + rate/skip controls bound to the shared WorldClock.
// Dragging or clicking the dial rotates the planet's solar hour smoothly at the player's standing location.
export function createClockControls(els: ClockControlElements, clock: WorldClock) {
  const { dial, date, rates, skips } = els;

  dial.innerHTML = buildDialSvg();
  const hand = dial.querySelector<SVGLineElement>('[data-dial="hand"]')!;
  const knob = dial.querySelector<SVGCircleElement>('[data-dial="knob"]')!;
  const label = dial.querySelector<SVGTextElement>('[data-dial="label"]')!;

  let currentHour = 12;
  let currentDaySeconds = DaySeconds;
  let dragging = false;
  let lastPickedHour = -1;

  function renderDial(hour: number) {
    const wrapped = ((hour % 24) + 24) % 24;
    const ang = ((wrapped - 12) / 24) * Math.PI * 2 - Math.PI * 0.5;
    const tx = 50 + Math.cos(ang) * 32;
    const ty = 50 + Math.sin(ang) * 32;
    hand.setAttribute("x2", tx.toFixed(1));
    hand.setAttribute("y2", ty.toFixed(1));
    knob.setAttribute("cx", tx.toFixed(1));
    knob.setAttribute("cy", ty.toFixed(1));
    const isDay = wrapped >= 6 && wrapped < 18;
    knob.setAttribute("fill", isDay ? "#f6dc96" : "#8fb6f6");
    const whole = Math.floor(wrapped) % 24;
    label.textContent = `${String(whole).padStart(2, "0")}h`;
    dial.setAttribute("aria-valuenow", String(whole));
  }

  function pickHourFromPointer(event: PointerEvent) {
    const rect = dial.getBoundingClientRect();
    const dx = event.clientX - (rect.left + rect.width * 0.5);
    const dy = event.clientY - (rect.top + rect.height * 0.5);
    if (Math.hypot(dx, dy) < 6) return;
    const ang = Math.atan2(dy, dx); // 0 = right (18h), -pi/2 = top (12h), +pi/2 = bottom (00h)
    const rawHour = (((ang + Math.PI * 0.5) / (Math.PI * 2)) * 24 + 12 + 24) % 24;
    const targetHour = Math.round(rawHour) % 24;
    if (targetHour === lastPickedHour) return;
    lastPickedHour = targetHour;
    // Forward jump in [0, 24) solar hours rotates the planet cleanly to the chosen local solar hour at the player's era.
    const deltaHours = ((targetHour - currentHour) % 24 + 24) % 24;
    if (deltaHours > 0.02) {
      clock.skip(deltaHours * (currentDaySeconds / 24));
      currentHour = targetHour;
      renderDial(targetHour);
    }
  }

  dial.addEventListener("pointerdown", (event) => {
    if (event.button !== 0) return;
    event.preventDefault();
    dragging = true;
    lastPickedHour = -1;
    dial.setPointerCapture(event.pointerId);
    pickHourFromPointer(event);
  });
  dial.addEventListener("pointermove", (event) => {
    if (!dragging) return;
    pickHourFromPointer(event);
  });
  for (const kind of ["pointerup", "pointercancel"] as const) {
    dial.addEventListener(kind, () => {
      dragging = false;
      lastPickedHour = -1;
    });
  }
  dial.addEventListener("keydown", (event) => {
    const solarHourSec = currentDaySeconds / 24;
    if (event.key === "ArrowRight" || event.key === "ArrowUp") {
      event.preventDefault();
      clock.skip(solarHourSec);
    } else if (event.key === "ArrowLeft" || event.key === "ArrowDown") {
      event.preventDefault();
      clock.skip(23 * solarHourSec);
    }
  });

  function button(parent: HTMLElement, labelText: string, act: () => void) {
    const made = document.createElement("button");
    made.type = "button";
    made.textContent = labelText;
    made.addEventListener("click", act);
    parent.append(made);
    return made;
  }
  const rateButtons = ClockRates.map((rate) => ({ rate, made: button(rates, rate === 0 ? "Hold" : readRate(rate), () => { clock.rate = rate; }) }));
  button(skips, "+1 day", () => clock.skip(currentDaySeconds));
  button(skips, "+1 season", () => clock.skip(SeasonSeconds));

  let lastDialKey = -1;
  let lastRate: number | undefined;

  return {
    paint(frame: Frame) {
      currentDaySeconds = solarDaySecondsOf(frame);
      const z = zonedClockAt(frame);
      const compact = readZonedClock(frame, true);
      if (date.textContent !== compact) date.textContent = compact;
      if (lastRate !== clock.rate) {
        lastRate = clock.rate;
        for (const { rate, made } of rateButtons) made.setAttribute("aria-pressed", String(rate === clock.rate));
      }
      if (!dragging) {
        currentHour = z.localHour;
        const dialKey = Math.round((((currentHour % 24) + 24) % 24) * 60);
        if (dialKey !== lastDialKey) {
          lastDialKey = dialKey;
          renderDial(currentHour);
        }
      }
      return z;
    },
  };
}

// The clock's face in the HUD (with live time-zone shift indicator) and its interactive 24-hour analog dial in the menu.
export function createClockPanel(menu: HTMLElement, hud: HTMLElement, clock: WorldClock) {
  const face = select(hud, "#clock");
  const toast = select(hud, "#clock-zone-toast");
  const controls = createClockControls({
    dial: select(menu, "#clock-dial"),
    date: select(menu, "#clock-date"),
    rates: select(menu, "#clock-rates"),
    skips: select(menu, "#clock-skips"),
  }, clock);

  let lastOffset: number | undefined;
  let toastTimer: ReturnType<typeof setTimeout> | undefined;
  let pulseTimer: ReturnType<typeof setTimeout> | undefined;

  function announceZoneShift(fromOffset: number, toOffset: number) {
    toast.textContent = zoneTransitionText(fromOffset, toOffset);
    toast.hidden = false;
    toast.dataset.visible = "true";
    face.dataset.shifted = "true";
    if (toastTimer) clearTimeout(toastTimer);
    if (pulseTimer) clearTimeout(pulseTimer);
    pulseTimer = setTimeout(() => { delete face.dataset.shifted; }, PulseDurationMs);
    toastTimer = setTimeout(() => {
      delete toast.dataset.visible;
      toast.hidden = true;
    }, ToastDurationMs);
  }

  return {
    reset() {
      lastOffset = undefined;
      if (toastTimer) clearTimeout(toastTimer);
      if (pulseTimer) clearTimeout(pulseTimer);
      delete face.dataset.shifted;
      delete toast.dataset.visible;
      toast.hidden = true;
    },
    press(code: string) {
      if (code === "KeyP") clock.toggle();
      else if (code === "Comma") clock.shift(-1);
      else if (code === "Period") clock.shift(1);
      else if (code === "KeyN") clock.skip(DaySeconds);
      else if (code === "KeyB") clock.skip(SeasonSeconds);
      else return false;
      return true;
    },
    paint(frame: Frame) {
      // Only mutate the menu analog dial & rate buttons when the menu is visible (avoids hidden SVG/DOM churn at 60-144 Hz).
      const z = menu.hidden ? zonedClockAt(frame) : controls.paint(frame);
      const hudText = `${readZonedClock(frame)} · ${readRate(clock.rate)}`;
      if (face.textContent !== hudText) face.textContent = hudText;
      if (frame.sphere) {
        if (lastOffset !== undefined && lastOffset !== z.offset) {
          announceZoneShift(lastOffset, z.offset);
        }
        lastOffset = z.offset;
      }
    },
  };
}
