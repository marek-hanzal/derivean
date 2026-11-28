import { Data3DTexture, LinearFilter, RedFormat, RepeatWrapping, UnsignedByteType } from "three/webgpu";
import { Fn, If, clamp, dot, float, fract, mix, smoothstep, texture3D, vec3 } from "three/tsl";
import type { Node } from "three/webgpu";

type Vec3 = Node<"vec3">;
type Float = Node<"float">;

const NoiseLutSize = 64;
const InvNoiseLut = 1 / NoiseLutSize;

// Precomputed 64^3 R8Unorm tiling 3D value-noise LUT (256 KB, L1-cache resident).
// Every octave in `groundColor` (including the 3-4-5 rotated octaves) shifts by exact integer multiples of 64 cells
// across `GroundRepeat` (32768 m), so hardware RepeatWrapping + trilinear filtering tiles 100% seamlessly
// across render-origin steps while replacing ~120 ALU hash/mix instructions per octave with 1 texture fetch!
let noiseLut: Data3DTexture | undefined;
function getGroundNoiseLut(): Data3DTexture {
  if (noiseLut) return noiseLut;
  const total = NoiseLutSize * NoiseLutSize * NoiseLutSize;
  const data = new Uint8Array(total);
  let idx = 0;
  for (let z = 0; z < NoiseLutSize; z++) {
    for (let y = 0; y < NoiseLutSize; y++) {
      for (let x = 0; x < NoiseLutSize; x++) {
        // Deterministic integer PCG3 hash matching uniform [0, 255] value noise distribution.
        let hx = (Math.imul(x, 1664525) + 1013904223) >>> 0;
        let hy = (Math.imul(y, 1664525) + 1013904223) >>> 0;
        let hz = (Math.imul(z, 1664525) + 1013904223) >>> 0;
        hx = (hx + Math.imul(hy, hz)) >>> 0;
        hy = (hy + Math.imul(hz, hx)) >>> 0;
        hz = (hz + Math.imul(hx, hy)) >>> 0;
        hx ^= hx >>> 16; hy ^= hy >>> 16; hz ^= hz >>> 16;
        hx = (hx + Math.imul(hy, hz)) >>> 0;
        data[idx++] = (hx >>> 24) & 0xff;
      }
    }
  }
  const tex = new Data3DTexture(data, NoiseLutSize, NoiseLutSize, NoiseLutSize);
  tex.format = RedFormat;
  tex.type = UnsignedByteType;
  tex.wrapS = tex.wrapT = tex.wrapR = RepeatWrapping;
  tex.minFilter = tex.magFilter = LinearFilter;
  tex.generateMipmaps = false;
  tex.needsUpdate = true;
  noiseLut = tex;
  return tex;
}

// A number 0…1 for a lattice cell.
export const groundHash = Fn(([at]: [Vec3]) => {
  const cell = fract(at.mul(0.1031)).toVar();
  cell.addAssign(dot(cell, cell.yzx.add(33.33)));
  return fract(cell.x.add(cell.y).mul(cell.z));
});

// Single hardware-trilinear 3D value-noise lookup in the precomputed 64^3 tiling LUT.
function groundNoise(at: Vec3) {
  return texture3D(getGroundNoiseLut(), at.add(0.5).mul(InvNoiseLut)).level(float(0)).r;
}

// What makes a stretch of one material look like ground instead of paint. None of it is simulated: the material
// and its colour come from the world, and this only varies that colour quietly in world space: stains over
// hundreds of metres, mottling over tens, grain over metres, and thin beds within one rock. Nothing here colours
// ground by its slope or its height.
export function groundColor(base: Vec3, at: Vec3, loose: Float, range: Float, edge: Float) {
  const turned = vec3(at.x.mul(3).add(at.z.mul(4)).div(5), at.y, at.z.mul(3).sub(at.x.mul(4)).div(5));
  // An octave in cells of `cell` metres, gone between `from` and `to` metres from the eye.
  const octave = (cell: number, offset: number, from: number, to: number) => {
    const value = float(0).toVar();
    const shown = smoothstep(from, to, range).oneMinus().mul(smoothstep(cell * 0.5, cell * 1.5, edge).oneMinus());
    If(shown.greaterThan(0), () => {
      value.assign(groundNoise(turned.div(cell).add(offset)).sub(0.5).mul(shown));
    });
    return value;
  };
  const stain = float(0).toVar();
  If(edge.lessThan(384), () => {
    stain.assign(groundNoise(at.div(256)).sub(0.5).mul(smoothstep(128, 384, edge).oneMinus()));
  });
  const mottle = octave(25.6, 3.7, 5000, 16000);
  const patchy = octave(6.4, 9.1, 1200, 4000);
  const fine = octave(1.6, 5.3, 120, 400);
  // Noise drawn out sixteen metres along the ground and half a metre up; loose ground has none.
  const bedded = float(0).toVar();
  const beds = smoothstep(30, 250, range).oneMinus().mul(smoothstep(0.25, 0.75, edge).oneMinus()).mul(loose.oneMinus());
  If(beds.greaterThan(0), () => {
    bedded.assign(groundNoise(vec3(at.x.div(16), at.y.mul(2), at.z.div(16))).sub(0.5).mul(beds));
  });
  const tone = float(1).add(stain.mul(0.3)).add(mottle.mul(mix(0.26, 0.34, loose))).add(patchy.mul(0.3)).add(fine.mul(0.26))
    .add(bedded.mul(0.3));
  // Stains run warm where they darken and pale where they bleach, as weathered ground does.
  const hue = mix(vec3(1.05, 0.99, 0.92), vec3(0.97, 1, 1.04), clamp(stain.mul(1.6).add(mottle.mul(0.8)).add(0.5), 0, 1));
  return base.mul(tone).mul(hue);
}
