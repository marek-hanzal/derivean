import type { WorldOptions } from "../../../contract/GameBridge";
import { select } from "../../dom/fn/select";
import { formatAge, parseAge } from "../../units/fn/age";
import { DefaultAge, DefaultSeed } from "../constant/ages";

// Minimal world setup form: seed and epoch (landing is chosen directly by clicking on the 3D planet).
// `onChange` fires with a valid choice each time it differs from the last one reported.
export function createWorldLauncher(root: HTMLElement, onChange: (options: WorldOptions) => void) {
  const form = select<HTMLFormElement>(root, "#world-form");
  const seed = select<HTMLInputElement>(root, "#seed");
  const age = select<HTMLInputElement>(root, "#age");
  const ageReadout = select(root, "#age-readout");
  const progress = select(root, "#progress");
  let reported = "";

  seed.value = String(DefaultSeed);
  age.value = formatAge(DefaultAge);

  function mark(input: HTMLInputElement, valid: boolean) {
    input.setAttribute("aria-invalid", String(!valid));
    return valid;
  }

  function read(): WorldOptions | undefined {
    const seedValue = Number(seed.value.trim());
    const years = parseAge(age.value);
    const ageInvalid = Number.isNaN(years);
    ageReadout.hidden = !ageInvalid;
    ageReadout.textContent = ageInvalid ? "years, or 250 Myr, 4.6 Gyr" : "";
    const valid = [
      mark(seed, /^\d+$/.test(seed.value.trim()) && Number.isSafeInteger(seedValue)),
      mark(age, !ageInvalid),
    ].every(Boolean);
    return valid ? { seed: seedValue, age: years } : undefined;
  }

  function commit() {
    const options = read();
    const key = JSON.stringify(options);
    if (!options || key === reported) return;
    reported = key;
    onChange(options);
  }

  form.addEventListener("change", commit);
  form.addEventListener("input", read);
  form.addEventListener("keydown", (event) => {
    if (event.key === "Enter") {
      event.preventDefault();
      commit();
    }
  });

  return {
    // Reports the initial choice.
    open: commit,
    // Lets the same choice be reported again, for a retry after the world failed to start.
    forget() { reported = ""; },
    progress(text: string) { progress.textContent = text; },
  };
}
