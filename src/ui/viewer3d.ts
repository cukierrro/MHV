/**
 * Minimal self-contained 3D molecular viewer (canvas 2D, painter's algorithm).
 *
 * MHV v1 loaded 3Dmol.js from a CDN, which contradicted the "no internet
 * connection required" claim in its own README. This renderer is ~250 lines,
 * has no dependencies, and keeps the single-file build genuinely offline.
 * It draws depth-sorted ball-and-stick with perspective, orbit/zoom controls
 * and per-element colouring.
 */

import type { Atom } from '../core/structure3d'

const CPK: Record<string, string> = {
  C: '#7f8896', N: '#4d7fe0', O: '#e2564f', P: '#e8a33d', S: '#d8c246', H: '#dfe4ea',
}
const RADIUS: Record<string, number> = { C: 1.7, N: 1.55, O: 1.52, P: 1.8, S: 1.8, H: 1.1 }

const BACKBONE = new Set(['P', 'OP1', 'OP2', "O5'", "C5'", "C4'", "C3'", "O3'", "C2'", "O2'", "C1'", "O4'"])

export type Style = 'ball-stick' | 'backbone' | 'spacefill'
export type ColorBy = 'element' | 'chain' | 'base'

const CHAIN_COLOR: Record<string, string> = { A: '#4da3ff', B: '#e0a33e' }
const BASE_COLOR: Record<string, string> = { A: '#4dbf9f', G: '#4d8fe0', C: '#e07a9f', U: '#e0b44d' }

interface Bond { i: number; j: number }

export class Viewer3D {
  private canvas: HTMLCanvasElement
  private ctx: CanvasRenderingContext2D
  private atoms: Atom[] = []
  private bonds: Bond[] = []
  private centre = [0, 0, 0]
  private rotX = -1.30 // helix axis (z) nearly vertical on screen
  private rotY = 0.35
  private zoom = 1
  private radius = 12
  private scale = 10
  private panX = 0
  private panY = 0
  private spin = false
  private raf = 0

  style: Style = 'ball-stick'
  colorBy: ColorBy = 'element'
  showAxis = true

  constructor(canvas: HTMLCanvasElement) {
    this.canvas = canvas
    this.ctx = canvas.getContext('2d')!
    this.attach()
  }

  setAtoms(atoms: Atom[]): void {
    this.atoms = atoms
    this.bonds = inferBonds(atoms)
    if (atoms.length) {
      const c = [0, 0, 0]
      for (const a of atoms) { c[0] += a.x; c[1] += a.y; c[2] += a.z }
      this.centre = c.map((v) => v / atoms.length) as [number, number, number]
      let r2 = 0
      for (const a of atoms) {
        r2 = Math.max(r2, (a.x - this.centre[0]) ** 2 + (a.y - this.centre[1]) ** 2 + (a.z - this.centre[2]) ** 2)
      }
      this.radius = Math.max(6, Math.sqrt(r2))
    }
    this.autoFit()
    this.draw()
  }

  toggleSpin(): void {
    this.spin = !this.spin
    if (this.spin) this.animate()
    else cancelAnimationFrame(this.raf)
  }

  resetView(): void {
    this.rotX = -1.30; this.rotY = 0.35; this.panX = 0; this.panY = 0
    this.autoFit()
    this.draw()
  }

  /** Scale so the whole duplex fits comfortably in the viewport. */
  autoFit(): void {
    const w = this.canvas.width / (window.devicePixelRatio || 1)
    const h = this.canvas.height / (window.devicePixelRatio || 1)
    if (!w || !h) return
    const base = Math.min(w, h) / 70
    this.zoom = Math.min(6, Math.max(0.2, (Math.min(w, h) * 0.40) / (this.radius * base)))
  }

  snapshot(): string { return this.canvas.toDataURL('image/png') }

  private animate = (): void => {
    this.rotY += 0.008
    this.draw()
    if (this.spin) this.raf = requestAnimationFrame(this.animate)
  }

  private attach(): void {
    let dragging = false
    let lx = 0
    let ly = 0
    let shift = false
    this.canvas.addEventListener('pointerdown', (e) => {
      dragging = true; lx = e.clientX; ly = e.clientY; shift = e.shiftKey
      this.canvas.setPointerCapture(e.pointerId)
    })
    this.canvas.addEventListener('pointermove', (e) => {
      if (!dragging) return
      const dx = e.clientX - lx
      const dy = e.clientY - ly
      lx = e.clientX; ly = e.clientY
      if (shift) { this.panX += dx; this.panY += dy }
      else { this.rotY += dx * 0.01; this.rotX += dy * 0.01 }
      this.draw()
    })
    this.canvas.addEventListener('pointerup', (e) => {
      dragging = false
      this.canvas.releasePointerCapture(e.pointerId)
    })
    this.canvas.addEventListener('wheel', (e) => {
      e.preventDefault()
      this.zoom *= e.deltaY > 0 ? 0.92 : 1.08
      this.zoom = Math.min(6, Math.max(0.2, this.zoom))
      this.draw()
    }, { passive: false })
  }

  resize(w: number, h: number): void {
    const dpr = Math.min(2, window.devicePixelRatio || 1)
    this.canvas.width = w * dpr
    this.canvas.height = h * dpr
    this.canvas.style.height = `${h}px`
    this.ctx.setTransform(dpr, 0, 0, dpr, 0, 0)
    this.autoFit()
    this.draw()
  }

  private project(a: { x: number; y: number; z: number }): [number, number, number] {
    const x0 = a.x - this.centre[0]
    const y0 = a.y - this.centre[1]
    const z0 = a.z - this.centre[2]
    const cy = Math.cos(this.rotY); const sy = Math.sin(this.rotY)
    const x1 = x0 * cy - z0 * sy
    const z1 = x0 * sy + z0 * cy
    const cx = Math.cos(this.rotX); const sx = Math.sin(this.rotX)
    const y2 = y0 * cx - z1 * sx
    const z2 = y0 * sx + z1 * cx

    const w = this.canvas.width / (window.devicePixelRatio || 1)
    const h = this.canvas.height / (window.devicePixelRatio || 1)
    const scale = (Math.min(w, h) / 70) * this.zoom
    this.scale = scale
    const persp = 260 / (260 + z2)
    return [w / 2 + this.panX + x1 * scale * persp, h / 2 + this.panY + y2 * scale * persp, z2]
  }

  private colorOf(a: Atom): string {
    if (this.colorBy === 'chain') return CHAIN_COLOR[a.chain] ?? '#888'
    if (this.colorBy === 'base') return BASE_COLOR[a.resName] ?? '#888'
    return CPK[a.element] ?? '#8892a0'
  }

  draw(): void {
    const ctx = this.ctx
    const w = this.canvas.width / (window.devicePixelRatio || 1)
    const h = this.canvas.height / (window.devicePixelRatio || 1)
    ctx.clearRect(0, 0, w, h)
    if (!this.atoms.length) {
      ctx.fillStyle = getVar('--text-faint')
      ctx.font = '13px ' + getVar('--sans')
      ctx.textAlign = 'center'
      ctx.fillText('Run a scan and pick a site to build the duplex', w / 2, h / 2)
      return
    }

    const visible = this.style === 'backbone'
      ? this.atoms.filter((a) => a.name === 'P' || a.name === "C1'" || a.name === "C4'")
      : this.atoms
    const idxMap = new Map(visible.map((a, i) => [a.serial, i]))
    const pts = visible.map((a) => this.project(a))

    if (this.showAxis) this.drawAxis(ctx)

    interface Prim { z: number; kind: 'b' | 'a'; i: number; j?: number }
    const prims: Prim[] = []
    for (let i = 0; i < visible.length; i++) prims.push({ z: pts[i][2], kind: 'a', i })
    if (this.style !== 'spacefill') {
      for (const b of this.bonds) {
        const i = idxMap.get(b.i)
        const j = idxMap.get(b.j)
        if (i === undefined || j === undefined) continue
        prims.push({ z: (pts[i][2] + pts[j][2]) / 2 + 0.01, kind: 'b', i, j })
      }
    }
    prims.sort((p, q) => q.z - p.z)

    const baseR = this.style === 'spacefill' ? 1 : this.style === 'backbone' ? 0.40 : 0.26
    for (const p of prims) {
      if (p.kind === 'b' && p.j !== undefined) {
        const [x1, y1, z1] = pts[p.i]
        const [x2, y2] = pts[p.j]
        ctx.strokeStyle = shade(this.colorOf(visible[p.i]), depthFactor(z1))
        ctx.lineWidth = Math.max(1.2, 0.16 * this.scale * persp(z1))
        ctx.lineCap = 'round'
        ctx.beginPath(); ctx.moveTo(x1, y1); ctx.lineTo(x2, y2); ctx.stroke()
      } else {
        const a = visible[p.i]
        const [x, y, z] = pts[p.i]
        const r = (RADIUS[a.element] ?? 1.5) * baseR * this.scale * persp(z)
        if (r < 0.4) continue
        const col = shade(this.colorOf(a), depthFactor(z))
        const g = ctx.createRadialGradient(x - r * 0.35, y - r * 0.35, r * 0.1, x, y, r)
        g.addColorStop(0, shade(col, 1.35))
        g.addColorStop(1, col)
        ctx.fillStyle = g
        ctx.beginPath(); ctx.arc(x, y, r, 0, Math.PI * 2); ctx.fill()
      }
    }
  }

  private drawAxis(ctx: CanvasRenderingContext2D): void {
    const zs = this.atoms.map((a) => a.z)
    const lo = Math.min(...zs) - 2
    const hi = Math.max(...zs) + 2
    const p1 = this.project({ x: this.centre[0], y: this.centre[1], z: lo })
    const p2 = this.project({ x: this.centre[0], y: this.centre[1], z: hi })
    ctx.strokeStyle = getVar('--line-strong')
    ctx.setLineDash([4, 5]); ctx.lineWidth = 1
    ctx.beginPath(); ctx.moveTo(p1[0], p1[1]); ctx.lineTo(p2[0], p2[1]); ctx.stroke()
    ctx.setLineDash([])
  }
}

function persp(z: number): number { return 260 / (260 + z) }
function depthFactor(z: number): number {
  return Math.max(0.42, Math.min(1.25, 1.12 - z / 90))
}

/** Accepts #rrggbb or rgb(r,g,b) and returns rgb(...) scaled by `f`. */
function shade(color: string, f: number): string {
  let r = 136, g = 136, b = 136
  if (color.startsWith('#')) {
    const m = color.slice(1)
    const h = m.length === 3 ? [...m].map((c) => c + c).join('') : m
    r = parseInt(h.slice(0, 2), 16); g = parseInt(h.slice(2, 4), 16); b = parseInt(h.slice(4, 6), 16)
  } else {
    const m = color.match(/-?\d+(\.\d+)?/g)
    if (m && m.length >= 3) { r = +m[0]; g = +m[1]; b = +m[2] }
  }
  if (!Number.isFinite(r) || !Number.isFinite(g) || !Number.isFinite(b)) { r = g = b = 136 }
  const cl = (v: number) => Math.max(0, Math.min(255, Math.round(v * f)))
  return `rgb(${cl(r)},${cl(g)},${cl(b)})`
}

function getVar(name: string): string {
  return getComputedStyle(document.documentElement).getPropertyValue(name).trim() || '#888'
}

/** Distance-based bond inference, restricted to sensible covalent ranges. */
function inferBonds(atoms: Atom[]): Bond[] {
  const bonds: Bond[] = []
  const CELL = 2.0
  const grid = new Map<string, number[]>()
  const key = (x: number, y: number, z: number) =>
    `${Math.floor(x / CELL)},${Math.floor(y / CELL)},${Math.floor(z / CELL)}`
  atoms.forEach((a, i) => {
    const k = key(a.x, a.y, a.z)
    const arr = grid.get(k)
    if (arr) arr.push(i); else grid.set(k, [i])
  })
  const seen = new Set<string>()
  atoms.forEach((a, i) => {
    const gx = Math.floor(a.x / CELL); const gy = Math.floor(a.y / CELL); const gz = Math.floor(a.z / CELL)
    for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) for (let dz = -1; dz <= 1; dz++) {
      for (const j of grid.get(`${gx + dx},${gy + dy},${gz + dz}`) ?? []) {
        if (j <= i) continue
        const b = atoms[j]
        const d2 = (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2
        if (d2 > 3.4 || d2 < 0.6) continue
        // do not bond across the two chains except where both are backbone-adjacent
        if (a.chain !== b.chain) continue
        if (Math.abs(a.resSeq - b.resSeq) > 1) continue
        if (Math.abs(a.resSeq - b.resSeq) === 1 && !(BACKBONE.has(a.name) && BACKBONE.has(b.name))) continue
        const k2 = `${i}-${j}`
        if (seen.has(k2)) continue
        seen.add(k2)
        bonds.push({ i: a.serial, j: b.serial })
      }
    }
  })
  return bonds
}
