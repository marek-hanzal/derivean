import { Bsc5PackedBase64, Bsc5StarCount } from "../constant/bsc5Data";
import { bvToLinearRgb } from "./starColor";

export interface StarCatalogue {
  count: number;
  // Unit J2000 equatorial vectors [x, y, z, ...] (length = count * 3)
  dirs: Float32Array;
  // Visual magnitudes V (length = count)
  mags: Float32Array;
  // Linear RGB colours from B-V [r, g, b, ...] (length = count * 3)
  colors: Float32Array;
}

let cached: StarCatalogue | undefined;

function decodeBase64(encoded: string): Uint8Array {
  if (typeof Buffer !== "undefined") {
    const buf = Buffer.from(encoded, "base64");
    return new Uint8Array(buf.buffer, buf.byteOffset, buf.byteLength);
  }
  const binary = atob(encoded);
  const out = new Uint8Array(binary.length);
  for (let i = 0; i < binary.length; i++) out[i] = binary.charCodeAt(i);
  return out;
}

// Decodes the packed Yale Bright Star Catalogue (BSC5, 9 096 J2000 stars) once and caches typed arrays.
export function loadBsc5Catalogue(): StarCatalogue {
  if (cached) return cached;
  const bytes = decodeBase64(Bsc5PackedBase64);
  const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  const count = Math.min(Bsc5StarCount, Math.floor(bytes.byteLength / 8));
  const dirs = new Float32Array(count * 3);
  const mags = new Float32Array(count);
  const colors = new Float32Array(count * 3);

  const twoPi = Math.PI * 2;
  const halfPi = Math.PI * 0.5;
  for (let i = 0; i < count; i++) {
    const off = i * 8;
    const ra = (view.getUint16(off, true) / 65535) * twoPi;
    const dec = (view.getInt16(off + 2, true) / 32767) * halfPi;
    const vmag = view.getInt16(off + 4, true) / 100;
    const bv = view.getInt16(off + 6, true) / 100;

    const cosDec = Math.cos(dec);
    dirs[i * 3 + 0] = cosDec * Math.cos(ra);
    dirs[i * 3 + 1] = cosDec * Math.sin(ra);
    dirs[i * 3 + 2] = Math.sin(dec);
    mags[i] = vmag;

    const [r, g, b] = bvToLinearRgb(bv);
    colors[i * 3 + 0] = r;
    colors[i * 3 + 1] = g;
    colors[i * 3 + 2] = b;
  }

  cached = { count, dirs, mags, colors };
  return cached;
}
