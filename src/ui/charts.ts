/** Small dependency-free canvas charts. */

function cssVar(n: string): string {
  return getComputedStyle(document.documentElement).getPropertyValue(n).trim() || '#888'
}

function setup(canvas: HTMLCanvasElement, h: number): CanvasRenderingContext2D {
  const dpr = Math.min(2, window.devicePixelRatio || 1)
  const w = canvas.clientWidth || 600
  canvas.width = w * dpr
  canvas.height = h * dpr
  canvas.style.height = `${h}px`
  const ctx = canvas.getContext('2d')!
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0)
  ctx.clearRect(0, 0, w, h)
  return ctx
}

export interface HistogramOptions {
  observed: number
  nullDraws: number[]
  xLabel?: string
  height?: number
}

/** Null distribution with the observation marked — the core statistical figure. */
export function drawNullHistogram(canvas: HTMLCanvasElement, o: HistogramOptions): void {
  const h = o.height ?? 220
  const ctx = setup(canvas, h)
  const w = canvas.clientWidth || 600
  const pad = { l: 46, r: 16, t: 14, b: 34 }
  const draws = o.nullDraws
  if (!draws.length) return

  const lo = Math.min(...draws, o.observed)
  const hi = Math.max(...draws, o.observed)
  const span = Math.max(1, hi - lo)
  const nBins = Math.min(40, Math.max(8, Math.ceil(Math.sqrt(draws.length))))
  const binW = span / nBins
  const bins = new Array<number>(nBins).fill(0)
  for (const d of draws) {
    const b = Math.min(nBins - 1, Math.floor((d - lo) / binW))
    bins[b]++
  }
  const maxCount = Math.max(...bins)

  const px = (v: number) => pad.l + ((v - lo) / span) * (w - pad.l - pad.r)
  const py = (c: number) => h - pad.b - (c / maxCount) * (h - pad.t - pad.b)

  // axes
  ctx.strokeStyle = cssVar('--line')
  ctx.lineWidth = 1
  ctx.beginPath()
  ctx.moveTo(pad.l, pad.t); ctx.lineTo(pad.l, h - pad.b); ctx.lineTo(w - pad.r, h - pad.b)
  ctx.stroke()

  // bars
  const barColor = cssVar('--line-strong')
  for (let i = 0; i < nBins; i++) {
    if (!bins[i]) continue
    const x0 = px(lo + i * binW)
    const x1 = px(lo + (i + 1) * binW)
    ctx.fillStyle = barColor
    ctx.fillRect(x0 + 0.5, py(bins[i]), Math.max(1, x1 - x0 - 1), h - pad.b - py(bins[i]))
  }

  // observation marker
  const ox = px(o.observed)
  ctx.strokeStyle = cssVar('--accent')
  ctx.lineWidth = 2
  ctx.beginPath(); ctx.moveTo(ox, pad.t - 4); ctx.lineTo(ox, h - pad.b); ctx.stroke()
  ctx.fillStyle = cssVar('--accent')
  ctx.beginPath()
  ctx.moveTo(ox, pad.t - 4); ctx.lineTo(ox - 5, pad.t - 12); ctx.lineTo(ox + 5, pad.t - 12)
  ctx.closePath(); ctx.fill()

  // labels
  ctx.fillStyle = cssVar('--text-faint')
  ctx.font = '11px ' + cssVar('--mono')
  ctx.textAlign = 'center'
  for (const v of [lo, (lo + hi) / 2, hi]) {
    ctx.fillText(fmtNum(v), px(v), h - pad.b + 15)
  }
  ctx.textAlign = 'right'
  ctx.fillText(String(maxCount), pad.l - 6, pad.t + 10)
  ctx.fillText('0', pad.l - 6, h - pad.b + 3)
  ctx.textAlign = 'left'
  ctx.fillStyle = cssVar('--accent')
  ctx.font = '11px ' + cssVar('--sans')
  const lbl = `observed = ${fmtNum(o.observed)}`
  ctx.fillText(lbl, Math.min(ox + 8, w - pad.r - ctx.measureText(lbl).width), pad.t + 6)
  ctx.fillStyle = cssVar('--text-faint')
  ctx.textAlign = 'center'
  ctx.fillText(o.xLabel ?? 'sites per replicate (null model)', (pad.l + w - pad.r) / 2, h - 4)
}

export interface TrackSite {
  from: number
  to: number
  label: string
  color: string
}

/** Linear transcript map with site positions. */
export function drawSiteTrack(
  canvas: HTMLCanvasElement, length: number, sites: TrackSite[], height = 96,
): void {
  const ctx = setup(canvas, height)
  const w = canvas.clientWidth || 600
  const pad = { l: 12, r: 12, t: 18, b: 22 }
  const trackY = pad.t + 16
  const trackH = 12
  const px = (v: number) => pad.l + (v / Math.max(1, length)) * (w - pad.l - pad.r)

  ctx.fillStyle = cssVar('--bg-inset')
  ctx.strokeStyle = cssVar('--line')
  roundRect(ctx, pad.l, trackY, w - pad.l - pad.r, trackH, 3)
  ctx.fill(); ctx.stroke()

  for (const s of sites) {
    const x0 = px(s.from)
    const x1 = Math.max(x0 + 2, px(s.to))
    ctx.fillStyle = s.color
    roundRect(ctx, x0, trackY - 3, x1 - x0, trackH + 6, 2)
    ctx.fill()
  }

  ctx.fillStyle = cssVar('--text-faint')
  ctx.font = '10.5px ' + cssVar('--mono')
  ctx.textAlign = 'left'
  ctx.fillText('1', pad.l, trackY + trackH + 15)
  ctx.textAlign = 'right'
  ctx.fillText(String(length) + ' nt', w - pad.r, trackY + trackH + 15)
  ctx.textAlign = 'center'
  for (let i = 1; i < 4; i++) {
    const p = Math.round((length * i) / 4)
    ctx.fillText(String(p), px(p), trackY + trackH + 15)
  }
}

export interface CurvePoint { x: number; y: number }

/** Titration curve: free miRNA fraction vs competitor copies (log x). */
export function drawCurve(
  canvas: HTMLCanvasElement,
  points: CurvePoint[],
  marks: Array<{ x: number; label: string; color: string }> = [],
  height = 220,
  yLabel = 'free miRNA (%)',
): void {
  const ctx = setup(canvas, height)
  const w = canvas.clientWidth || 600
  const pad = { l: 48, r: 16, t: 14, b: 34 }
  if (!points.length) return
  const xs = points.map((p) => Math.log10(Math.max(1, p.x)))
  const xlo = Math.min(...xs)
  const xhi = Math.max(...xs)
  const px = (lx: number) => pad.l + ((lx - xlo) / Math.max(1e-9, xhi - xlo)) * (w - pad.l - pad.r)
  const py = (v: number) => height - pad.b - (v / 100) * (height - pad.t - pad.b)

  ctx.strokeStyle = cssVar('--line')
  ctx.beginPath()
  for (const v of [0, 25, 50, 75, 100]) {
    ctx.moveTo(pad.l, py(v)); ctx.lineTo(w - pad.r, py(v))
  }
  ctx.stroke()

  for (const m of marks) {
    const x = px(Math.log10(Math.max(1, m.x)))
    ctx.strokeStyle = m.color
    ctx.setLineDash([4, 4]); ctx.lineWidth = 1.5
    ctx.beginPath(); ctx.moveTo(x, pad.t); ctx.lineTo(x, height - pad.b); ctx.stroke()
    ctx.setLineDash([])
    ctx.fillStyle = m.color
    ctx.font = '10px ' + cssVar('--sans')
    ctx.save(); ctx.translate(x + 4, pad.t + 4); ctx.textAlign = 'left'
    ctx.fillText(m.label, 0, 6); ctx.restore()
  }

  ctx.strokeStyle = cssVar('--accent')
  ctx.lineWidth = 2
  ctx.beginPath()
  points.forEach((p, i) => {
    const X = px(Math.log10(Math.max(1, p.x)))
    const Y = py(p.y)
    if (i === 0) ctx.moveTo(X, Y); else ctx.lineTo(X, Y)
  })
  ctx.stroke()

  ctx.fillStyle = cssVar('--text-faint')
  ctx.font = '11px ' + cssVar('--mono')
  ctx.textAlign = 'right'
  for (const v of [0, 50, 100]) ctx.fillText(String(v), pad.l - 6, py(v) + 3)
  ctx.textAlign = 'center'
  for (let e = Math.ceil(xlo); e <= Math.floor(xhi); e++) {
    ctx.fillText(`1e${e}`, px(e), height - pad.b + 15)
  }
  ctx.fillText('competitor copies per cell', (pad.l + w - pad.r) / 2, height - 3)
  ctx.save()
  ctx.translate(11, height / 2); ctx.rotate(-Math.PI / 2); ctx.textAlign = 'center'
  ctx.fillText(yLabel, 0, 0); ctx.restore()
}

function roundRect(
  ctx: CanvasRenderingContext2D, x: number, y: number, w: number, h: number, r: number,
): void {
  ctx.beginPath()
  ctx.moveTo(x + r, y)
  ctx.arcTo(x + w, y, x + w, y + h, r)
  ctx.arcTo(x + w, y + h, x, y + h, r)
  ctx.arcTo(x, y + h, x, y, r)
  ctx.arcTo(x, y, x + w, y, r)
  ctx.closePath()
}

function fmtNum(v: number): string {
  return Math.abs(v) >= 1000 ? v.toExponential(1) : String(Math.round(v * 10) / 10)
}
