import './ui/styles.css'
import { allMiRNAs, byOrganism, organismCounts, findMiRNA, type MiRNA } from './data/mirbase'
import { scanOne, collapseBySeed, distinctSeeds, type Site, type ScanOptions } from './core/scan'
import { toRNA, revComp } from './core/thermo'
import { isCodingSequence, cai } from './core/codon'
import { translate } from './core/shuffle'
import { analyseSponge, copiesRequired, REFERENCE_MIRNA_ABUNDANCE, type ThresholdKey } from './core/cerna'
import { buildDuplex, toPDB } from './core/structure3d'
import { Viewer3D } from './ui/viewer3d'
import { drawNullHistogram, drawSiteTrack, drawCurve } from './ui/charts'
import { runNullModel, type NullOutcome } from './core/runner'
import type { SeedType } from './core/seed'
import { REGIONS, THREE_PRIME_SPAN, THREE_PRIME_TIERS, type Architecture } from './core/architecture'
import ScanWorker from './workers/scan.worker?worker&inline'

const VERSION = '2.1.0'
const PARAM_SET = 'Turner 2004 (Xia 1998 WC; NNDB GU tables)'

/* ============================================================ state */

type Tab = 'sites' | 'null' | 'stoich' | 'model3d' | 'methods'

interface AppState {
  target: string
  targetName: string
  panel: 'single' | 'curated' | 'human' | 'custom'
  singleMiR: string
  customList: string
  minSeed: SeedType[]
  allowGU: boolean
  accessibility: boolean
  sodium: number
  cooperativity: boolean
  collapseFamilies: boolean
  nonCanonical: boolean
  regionFilter: { minSeedWC: number; minThreePrimeRun: number; maxCentralWC: number }
  nullModel: 'mono' | 'dinuc' | 'synonymous'
  replicates: number
  rngSeed: number
  tab: Tab
  sites: Site[]
  nullResult: (NullOutcome & { model: string }) | null
  running: boolean
  ranOn: 'worker' | 'main-thread' | null
  progress: { done: number; of: number } | null
  selectedSite: number
  sortKey: keyof Site | 'seedRank'
  sortDir: 1 | -1
  stoich: {
    mirnaCopies: number
    competitorCopies: number
    sitesPerCompetitor: number
    dG: number
    volume: number
    threshold: ThresholdKey
  }
}

const CURATED: string[] = [
  'hsa-let-7a-5p', 'hsa-miR-98-5p', 'hsa-miR-15a-5p', 'hsa-miR-15b-5p', 'hsa-miR-16-5p',
  'hsa-miR-29a-3p', 'hsa-miR-34a-5p', 'hsa-miR-101-3p', 'hsa-miR-124-3p', 'hsa-miR-125b-5p',
  'hsa-miR-126-3p', 'hsa-miR-143-3p', 'hsa-miR-145-5p', 'hsa-miR-200a-3p', 'hsa-miR-200b-3p',
  'hsa-miR-205-5p', 'hsa-miR-9-5p', 'hsa-miR-10b-5p', 'hsa-miR-17-5p', 'hsa-miR-18a-5p',
  'hsa-miR-19a-3p', 'hsa-miR-21-5p', 'hsa-miR-31-5p', 'hsa-miR-92a-3p', 'hsa-miR-155-5p',
  'hsa-miR-221-3p', 'hsa-miR-222-3p',
]

const EXAMPLE = `>Spike_fragment_BNT162b2_5875-5954 example target
CGATTCCACCGAGTGCTCCAACCTGCTGCTGCAGTACGGCAGCTTCTGCACCCAGCTGAAAAGAGCCCTGACAGGGATCG`

const S: AppState = {
  target: '',
  targetName: 'query',
  panel: 'curated',
  singleMiR: 'hsa-miR-15a-5p',
  customList: '',
  minSeed: ['8mer', '7mer-m8', '7mer-A1', '6mer'],
  allowGU: false,
  accessibility: false,
  sodium: 1.0,
  cooperativity: true,
  collapseFamilies: true,
  nonCanonical: false,
  regionFilter: { minSeedWC: 0, minThreePrimeRun: 0, maxCentralWC: 30 },
  nullModel: 'dinuc',
  replicates: 200,
  rngSeed: 20260811,
  tab: 'sites',
  sites: [],
  nullResult: null,
  running: false,
  ranOn: null,
  progress: null,
  selectedSite: 0,
  sortKey: 'dGTotal',
  sortDir: 1,
  stoich: {
    mirnaCopies: 30000,
    competitorCopies: 1000,
    sitesPerCompetitor: 2,
    dG: -20,
    volume: 2400,
    threshold: 'esc',
  },
}

let viewer: Viewer3D | null = null

/* ============================================================ helpers */

const $ = <T extends HTMLElement = HTMLElement>(sel: string): T =>
  document.querySelector(sel) as T
const esc = (s: string): string =>
  s.replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]!))

function parseFasta(raw: string): { name: string; seq: string } {
  const lines = raw.split(/\r?\n/)
  let name = 'query'
  let seq = ''
  for (const l of lines) {
    if (l.startsWith('>')) { name = l.slice(1).trim().split(/\s+/)[0] || 'query'; continue }
    seq += l.trim()
  }
  return { name, seq: toRNA(seq) }
}

function selectedMiRNAs(): MiRNA[] {
  switch (S.panel) {
    case 'single': {
      const m = findMiRNA(S.singleMiR)
      return m ? [m] : []
    }
    case 'curated':
      return CURATED.map((n) => findMiRNA(n)).filter((m): m is MiRNA => !!m)
    case 'human':
      return byOrganism('hsa')
    case 'custom': {
      const out: MiRNA[] = []
      for (const line of S.customList.split(/[\n,;]+/)) {
        const t = line.trim()
        if (!t) continue
        const m = findMiRNA(t)
        if (m) out.push(m)
        else if (/^[ACGUTacgut]{15,30}$/.test(t)) out.push({ name: t.slice(0, 12), organism: 'user', seq: toRNA(t) })
      }
      return out
    }
  }
}

function scanOptions(): ScanOptions {
  return {
    minSeed: S.minSeed,
    allowGUInSeed: S.allowGU,
    computeAccessibility: S.accessibility,
    sodiumMolar: S.sodium,
    cooperativity: S.cooperativity ? { minGap: 8, maxGap: 40, bonus: -0.6 } : null,
    nonCanonical: S.nonCanonical,
    regionFilter: (S.regionFilter.minSeedWC > 0 || S.regionFilter.minThreePrimeRun > 0
      || S.regionFilter.maxCentralWC < 30)
      ? {
          minSeedWC: S.regionFilter.minSeedWC || undefined,
          minThreePrimeRun: S.regionFilter.minThreePrimeRun || undefined,
          maxCentralWC: S.regionFilter.maxCentralWC < 30 ? S.regionFilter.maxCentralWC : undefined,
        }
      : null,
  }
}

const seedPill = (t: SeedType): string => {
  const cls = t === '8mer' ? 's8' : t === '7mer-m8' ? 's7m8'
    : t === '7mer-A1' ? 's7a1' : t === '6mer' ? 's6' : 'snc'
  return `<span class="pill ${cls}">${t}</span>`
}

/* ============================================================ sidebar */

function renderSidebar(): void {
  const counts = organismCounts()
  const mirs = selectedMiRNAs()
  const seq = S.target
  const coding = seq.length >= 60 && isCodingSequence(seq)

  $('#sidebar').innerHTML = `
    <div class="card">
      <h2>Target</h2>
      <div class="group">
        <textarea id="targetInput" rows="7" spellcheck="false"
          placeholder="Paste RNA/DNA sequence or FASTA. 3'UTR, full mRNA or CDS.">${esc(rawTargetBox)}</textarea>
        <div class="row" style="margin-top:8px">
          <button class="sm" id="exampleBtn">Load example</button>
          <button class="sm" id="clearBtn">Clear</button>
        </div>
        <div class="hint" id="seqInfo">${
          seq
            ? `<strong>${seq.length}</strong> nt &middot; GC ${gcPct(seq)}% &middot; ${
                coding
                  ? `<span class="pill ok">valid CDS</span> CAI ${cai(seq).toFixed(3)} &middot; ${Math.floor(seq.length / 3) - 1} aa`
                  : '<span class="pill snc">not a clean CDS</span> synonymous null unavailable'
              }`
            : 'No sequence loaded.'
        }</div>
      </div>
    </div>

    <div class="card">
      <h2>miRNA set</h2>
      <div class="group">
        <select id="panelSel">
          <option value="single"${S.panel === 'single' ? ' selected' : ''}>Single miRNA</option>
          <option value="curated"${S.panel === 'curated' ? ' selected' : ''}>Curated disease panel (27)</option>
          <option value="human"${S.panel === 'human' ? ' selected' : ''}>All human miRNAs (${counts.hsa})</option>
          <option value="custom"${S.panel === 'custom' ? ' selected' : ''}>Custom list</option>
        </select>
      </div>
      ${S.panel === 'single' ? `
      <div class="group">
        <label>miRNA</label>
        <input type="text" id="singleMiR" list="mirList" value="${esc(S.singleMiR)}" spellcheck="false">
        <datalist id="mirList">${
          allMiRNAs().slice(0, 4000).map((m) => `<option value="${m.name}">`).join('')
        }</datalist>
        <div class="hint mono">${esc(findMiRNA(S.singleMiR)?.seq ?? 'unknown miRNA')}</div>
      </div>` : ''}
      ${S.panel === 'custom' ? `
      <div class="group">
        <label>Names or sequences, one per line</label>
        <textarea id="customList" rows="5" spellcheck="false">${esc(S.customList)}</textarea>
      </div>` : ''}
      ${S.panel === 'curated' ? `
      <div class="note small">Guide-strand arms only. The curated panel deliberately uses
      <span class="mono">miR-143-3p</span>, <span class="mono">miR-200a-3p</span>,
      <span class="mono">miR-101-3p</span> and so on: the tumour-suppressor biology attributed
      to these miRNAs belongs to the -3p arm, and the -5p passenger arm has a different seed
      and different targets.</div>` : ''}
      <div class="hint"><strong>${mirs.length}</strong> miRNA${mirs.length === 1 ? '' : 's'} selected</div>
    </div>

    <div class="card">
      <h2>Site criteria</h2>
      <div class="group">
        <label>Seed classes counted</label>
        ${(['8mer', '7mer-m8', '7mer-A1', '6mer'] as SeedType[]).map((t) => `
          <label class="check"><input type="checkbox" data-seed="${t}"
            ${S.minSeed.includes(t) ? 'checked' : ''}><span class="lbl">${t}</span></label>`).join('')}
      </div>
      <label class="check"><input type="checkbox" id="allowGU" ${S.allowGU ? 'checked' : ''}>
        <span class="lbl">Allow one G:U wobble in the seed</span></label>
      <label class="check"><input type="checkbox" id="coop" ${S.cooperativity ? 'checked' : ''}>
        <span class="lbl">Cooperativity bonus for sites 8&ndash;40 nt apart
        <span class="faint">(Grimson 2007; &minus;0.6 kcal/mol)</span></span></label>
      <label class="check"><input type="checkbox" id="acc" ${S.accessibility ? 'checked' : ''}>
        <span class="lbl">Compute &Delta;G<sub>open</sub> accessibility
        <span class="faint">(slow &mdash; local fold per site)</span></span></label>
      <div class="group" style="margin-top:12px">
        <label>Monovalent salt (mol/L Na<sup>+</sup>)</label>
        <select id="sodium">
          <option value="1"${S.sodium === 1 ? ' selected' : ''}>1.00 &mdash; Turner standard state (default)</option>
          <option value="0.15"${S.sodium === 0.15 ? ' selected' : ''}>0.15 &mdash; physiological (approximation)</option>
          <option value="0.1"${S.sodium === 0.1 ? ' selected' : ''}>0.10</option>
        </select>
        <div class="hint">The non-standard option applies Owczarzy 2008, which was fitted to
        <em>DNA</em>. It is an approximation for RNA and is reported as a separate column.</div>
      </div>
    </div>

    <div class="card">
      <h2>Pairing architecture</h2>
      <p class="sub">Most tools score the seed and stop. Benchmarked against
      AGO chimeric reads, only 21&ndash;39% of real interactions have one.</p>
      <label class="check"><input type="checkbox" id="nonCanon" ${S.nonCanonical ? 'checked' : ''}>
        <span class="lbl">Discover non-canonical sites
        <span class="faint">centered, nucleation-bulge, 3&prime;-driven &mdash; scans every position, slower</span></span></label>
      <div class="group" style="margin-top:12px">
        <label>Minimum seed pairs (2&ndash;8)</label>
        <input type="range" id="rfSeed" min="0" max="7" step="1" value="${S.regionFilter.minSeedWC}">
        <div class="hint">${S.regionFilter.minSeedWC === 0 ? 'no requirement' : `at least ${S.regionFilter.minSeedWC}/7`}</div>
      </div>
      <div class="group">
        <label>Minimum contiguous 3&prime; run (${THREE_PRIME_SPAN.from}&ndash;${THREE_PRIME_SPAN.to})</label>
        <input type="range" id="rf3p" min="0" max="16" step="1" value="${S.regionFilter.minThreePrimeRun}">
        <div class="hint">${S.regionFilter.minThreePrimeRun === 0
          ? 'no requirement'
          : `at least ${S.regionFilter.minThreePrimeRun} nt &mdash; ${
              S.regionFilter.minThreePrimeRun >= THREE_PRIME_TIERS.strong
                ? '7mer-m8-equivalent affinity'
                : S.regionFilter.minThreePrimeRun >= THREE_PRIME_TIERS.detectable
                  ? '6mer-equivalent affinity'
                  : 'below the 10 nt functional threshold'} (Hall &amp; Bartel 2025)`}</div>
      </div>
      <div class="group">
        <label>Maximum central pairs (9&ndash;12)</label>
        <input type="range" id="rfCentral" min="0" max="4" step="1"
          value="${Math.min(4, S.regionFilter.maxCentralWC)}">
        <div class="hint">${S.regionFilter.maxCentralWC >= 4
          ? 'no requirement'
          : `at most ${S.regionFilter.maxCentralWC} &mdash; central pairing is destabilising in loaded RISC`}</div>
      </div>
    </div>

    <div class="card">
      <h2>Null model</h2>
      <p class="sub">A site count means nothing without one.</p>
      <div class="group">
        <select id="nullModel">
          <option value="dinuc"${S.nullModel === 'dinuc' ? ' selected' : ''}>Dinucleotide shuffle</option>
          <option value="mono"${S.nullModel === 'mono' ? ' selected' : ''}>Mononucleotide shuffle</option>
          <option value="synonymous"${S.nullModel === 'synonymous' ? ' selected' : ''}
            ${coding ? '' : ' disabled'}>Synonymous recoding${coding ? '' : ' (needs a CDS)'}</option>
        </select>
        <div class="hint">${nullBlurb()}</div>
      </div>
      <label class="check"><input type="checkbox" id="collapseFam" ${S.collapseFamilies ? 'checked' : ''}>
        <span class="lbl">Collapse miRNAs sharing a seed
        <span class="faint">(${mirs.length} selected &rarr; ${distinctSeeds(mirs)} distinct seeds)</span></span></label>
      <div class="row">
        <div>
          <label>Replicates</label>
          <input type="number" id="replicates" min="20" max="10000" step="20" value="${S.replicates}">
        </div>
        <div>
          <label>RNG seed</label>
          <input type="number" id="rngSeed" value="${S.rngSeed}">
        </div>
      </div>
      <div class="hint">Same seed + same inputs = identical output, so a reviewer can reproduce the run.</div>
    </div>

    <button class="primary" id="runBtn" style="width:100%" ${S.running || !seq ? 'disabled' : ''}>
      ${S.running ? 'Running…' : 'Run analysis'}
    </button>
    ${S.progress ? `<div class="progress"><i style="width:${
      (100 * S.progress.done) / S.progress.of}%"></i></div>
      <div class="hint" style="text-align:center" id="progressLabel">${S.progress.done} / ${S.progress.of} replicates</div>
      ${S.ranOn === 'main-thread' ? '<div class="hint" style="text-align:center">worker unavailable under file:// — running on the main thread</div>' : ''}` : ''}
  `
  bindSidebar()
}

function nullBlurb(): string {
  switch (S.nullModel) {
    case 'mono': return 'Controls base composition only. Weakest of the three.'
    case 'dinuc': return 'Preserves composition <em>and</em> dinucleotide bias (Altschul &amp; Erikson). Default.'
    case 'synonymous':
      return 'Resamples codons so the encoded protein is unchanged. For a codon-optimised ' +
        'therapeutic mRNA this is the only null that answers the question worth asking: of all ' +
        'sequences that could encode this protein, is the one that was chosen unusual?'
  }
}

let rawTargetBox = ''

function gcPct(s: string): string {
  let n = 0
  for (const c of s) if (c === 'G' || c === 'C') n++
  return ((100 * n) / Math.max(1, s.length)).toFixed(1)
}

function bindSidebar(): void {
  const ta = $<HTMLTextAreaElement>('#targetInput')
  ta.addEventListener('input', () => {
    rawTargetBox = ta.value
    const p = parseFasta(ta.value)
    S.target = p.seq
    S.targetName = p.name
    const info = $('#seqInfo')
    const coding = S.target.length >= 60 && isCodingSequence(S.target)
    info.innerHTML = S.target
      ? `<strong>${S.target.length}</strong> nt &middot; GC ${gcPct(S.target)}% &middot; ${
          coding ? `<span class="pill ok">valid CDS</span> CAI ${cai(S.target).toFixed(3)}`
                 : '<span class="pill snc">not a clean CDS</span>'}`
      : 'No sequence loaded.'
    $<HTMLButtonElement>('#runBtn').disabled = !S.target || S.running
  })

  $('#exampleBtn').onclick = () => { rawTargetBox = EXAMPLE; const p = parseFasta(EXAMPLE); S.target = p.seq; S.targetName = p.name; renderSidebar() }
  $('#clearBtn').onclick = () => { rawTargetBox = ''; S.target = ''; S.sites = []; S.nullResult = null; renderAll() }

  $<HTMLSelectElement>('#panelSel').onchange = (e) => {
    S.panel = (e.target as HTMLSelectElement).value as AppState['panel']; renderSidebar()
  }
  const sm = document.querySelector<HTMLInputElement>('#singleMiR')
  if (sm) sm.onchange = () => { S.singleMiR = sm.value.trim(); renderSidebar() }
  const cl = document.querySelector<HTMLTextAreaElement>('#customList')
  if (cl) cl.oninput = () => { S.customList = cl.value }

  document.querySelectorAll<HTMLInputElement>('[data-seed]').forEach((cb) => {
    cb.onchange = () => {
      const t = cb.dataset.seed as SeedType
      S.minSeed = cb.checked ? [...S.minSeed, t] : S.minSeed.filter((x) => x !== t)
    }
  })
  $<HTMLInputElement>('#allowGU').onchange = (e) => { S.allowGU = (e.target as HTMLInputElement).checked }
  $<HTMLInputElement>('#coop').onchange = (e) => { S.cooperativity = (e.target as HTMLInputElement).checked }
  $<HTMLInputElement>('#acc').onchange = (e) => { S.accessibility = (e.target as HTMLInputElement).checked }
  $<HTMLSelectElement>('#sodium').onchange = (e) => { S.sodium = parseFloat((e.target as HTMLSelectElement).value) }
  $<HTMLSelectElement>('#nullModel').onchange = (e) => {
    S.nullModel = (e.target as HTMLSelectElement).value as AppState['nullModel']; renderSidebar()
  }
  $<HTMLInputElement>('#nonCanon').onchange = (e) => { S.nonCanonical = (e.target as HTMLInputElement).checked; renderSidebar() }
  $<HTMLInputElement>('#rfSeed').oninput = (e) => { S.regionFilter.minSeedWC = +(e.target as HTMLInputElement).value; renderSidebar() }
  $<HTMLInputElement>('#rf3p').oninput = (e) => { S.regionFilter.minThreePrimeRun = +(e.target as HTMLInputElement).value; renderSidebar() }
  $<HTMLInputElement>('#rfCentral').oninput = (e) => {
    const v = +(e.target as HTMLInputElement).value
    S.regionFilter.maxCentralWC = v >= 4 ? 30 : v
    renderSidebar()
  }
  $<HTMLInputElement>('#collapseFam').onchange = (e) => { S.collapseFamilies = (e.target as HTMLInputElement).checked; renderSidebar() }
  $<HTMLInputElement>('#replicates').onchange = (e) => { S.replicates = Math.max(20, +(e.target as HTMLInputElement).value) }
  $<HTMLInputElement>('#rngSeed').onchange = (e) => { S.rngSeed = +(e.target as HTMLInputElement).value }
  $('#runBtn').onclick = run
}

/* ============================================================ run */

function run(): void {
  const mirs = selectedMiRNAs()
  if (!S.target || !mirs.length) return
  S.running = true
  S.ranOn = null
  S.progress = { done: 0, of: S.replicates }
  S.sites = []
  S.nullResult = null
  renderAll()

  // Deterministic site scan first (fast), then the null model.
  setTimeout(() => {
    const opts = scanOptions()
    const found: Site[] = []
    const cap = S.panel === 'human' ? 400 : mirs.length
    for (const m of mirs.slice(0, cap)) {
      found.push(...scanOne(m.name, m.seq, S.target, S.targetName, opts))
    }
    S.sites = found.sort((a, b) => a.dGTotal - b.dGTotal)
    S.selectedSite = 0
    renderAll()
  }, 10)

  const counted = S.minSeed.filter((t) => t !== '6mer')
  runNullModel(
    {
      target: S.target,
      mirnas: (S.collapseFamilies ? collapseBySeed(mirs) : mirs).map((m) => ({ name: m.name, seq: m.seq })),
      model: S.nullModel,
      replicates: S.replicates,
      seed: S.rngSeed,
      allowGUInSeed: S.allowGU,
      countSeedTypes: counted.length ? counted : S.minSeed,
    },
    () => new ScanWorker(),
    (done, of) => {
      S.progress = { done, of }
      const bar = document.querySelector<HTMLElement>('.progress > i')
      const lbl = document.querySelector<HTMLElement>('#progressLabel')
      if (bar) bar.style.width = `${(100 * done) / of}%`
      if (lbl) lbl.textContent = `${done} / ${of} replicates`
      if (!bar) renderSidebar()
    },
    (out) => {
      S.nullResult = { ...out, model: S.nullModel }
      S.ranOn = out.ranOn
      S.running = false
      S.progress = null
      renderAll()
    },
    () => { S.ranOn = 'main-thread'; renderSidebar() },
  )
}

/* ============================================================ content */

function renderContent(): void {
  const tabs: Array<[Tab, string]> = [
    ['sites', 'Sites'],
    ['null', 'Null model'],
    ['stoich', 'Stoichiometry'],
    ['model3d', '3D duplex'],
    ['methods', 'Methods &amp; export'],
  ]
  const body = {
    sites: sitesTab,
    null: nullTab,
    stoich: stoichTab,
    model3d: modelTab,
    methods: methodsTab,
  }[S.tab]()

  $('#content').innerHTML = `
    <div class="tabs">${tabs.map(([id, label]) =>
      `<button class="tab ${S.tab === id ? 'active' : ''}" data-tab="${id}">${label}</button>`).join('')}</div>
    ${body}`

  document.querySelectorAll<HTMLElement>('.tab').forEach((t) => {
    t.onclick = () => { S.tab = t.dataset.tab as Tab; renderContent() }
  })
  afterRender()
}

/* ---------------------------------------------------------- sites */

function sitesTab(): string {
  if (!S.sites.length) {
    return `<div class="empty"><div class="big">No sites yet</div>
      Paste a target sequence and run the analysis.</div>`
  }
  const s = S.sites
  const byType = (t: SeedType) => s.filter((x) => x.seedType === t).length
  const best = s[0]

  return `
  <div class="kpis">
    <div class="kpi"><div class="k">Sites found</div><div class="v">${s.length}</div>
      <div class="d">${new Set(s.map((x) => x.mirna)).size} distinct miRNAs</div></div>
    <div class="kpi"><div class="k">8mer / 7mer-m8</div><div class="v">${byType('8mer')} / ${byType('7mer-m8')}</div>
      <div class="d">7mer-A1 ${byType('7mer-A1')} &middot; 6mer ${byType('6mer')}</div></div>
    <div class="kpi"><div class="k">Best &Delta;G</div><div class="v">${best.dG.toFixed(2)}</div>
      <div class="d">kcal/mol &middot; ${esc(best.mirna)}</div></div>
    <div class="kpi"><div class="k">Sites per kb</div><div class="v">${(1000 * s.length / S.target.length).toFixed(1)}</div>
      <div class="d">over ${S.target.length} nt</div></div>
  </div>

  <div class="card">
    <h2>Site map</h2>
    <div class="canvas-wrap"><canvas id="trackCanvas"></canvas></div>
  </div>

  <div class="card">
    <h2>Predicted sites</h2>
    <p class="sub">&Delta;G is the RNAduplex-style minimum free energy of hybridisation at 37&nbsp;&deg;C,
    1&nbsp;M Na<sup>+</sup>. Click a row to load it into the 3D builder.</p>
    <div class="table-wrap"><table>
      <thead><tr>
        <th data-sort="mirna">miRNA</th>
        <th data-sort="seedRank">Seed</th>
        <th class="num" data-sort="from">Position</th>
        <th class="num" data-sort="dG">&Delta;G</th>
        ${S.sodium !== 1 ? '<th class="num" data-sort="dGSalt">&Delta;G<sub>salt</sub></th>' : ''}
        ${S.accessibility ? '<th class="num" data-sort="dGOpen">&Delta;G<sub>open</sub></th>' : ''}
        <th class="num" data-sort="dGTotal">&Delta;G<sub>total</sub></th>
        <th class="num" data-sort="auContent">AU%</th>
        <th>Flags</th>
      </tr></thead>
      <tbody>${sortedSites().map((x, i) => `
        <tr data-site="${i}" style="cursor:pointer">
          <td class="mono">${esc(x.mirna)}</td>
          <td>${seedPill(x.seedType)}</td>
          <td class="num">${x.from}&ndash;${x.to}</td>
          <td class="num">${x.dG.toFixed(2)}</td>
          ${S.sodium !== 1 ? `<td class="num">${x.dGSalt.toFixed(2)}</td>` : ''}
          ${S.accessibility ? `<td class="num">${x.dGOpen === null ? '&ndash;' : x.dGOpen.toFixed(2)}</td>` : ''}
          <td class="num"><strong>${x.dGTotal.toFixed(2)}</strong></td>
          <td class="num">${x.auContent.toFixed(0)}</td>
          <td>${x.supplementary3p ? '<span class="pill info">3&prime; supp</span> ' : ''}
              ${x.cooperative ? '<span class="pill ok">coop</span> ' : ''}
              ${x.seedGU ? `<span class="pill warn">${x.seedGU} G:U</span>` : ''}</td>
        </tr>`).join('')}
      </tbody>
    </table></div>
  </div>

  <div class="card">
    <h2>Duplex — ${esc(S.sites[S.selectedSite]?.mirna ?? '')}</h2>
    ${alignmentBlock(S.sites[S.selectedSite])}
  </div>

  <div class="card">
    <h2>Pairing architecture</h2>
    ${architectureBlock(S.sites[S.selectedSite])}
  </div>`
}

function sortedSites(): Site[] {
  const k = S.sortKey
  const arr = [...S.sites]
  arr.sort((a, b) => {
    const av = k === 'seedRank' ? seedOrder(a.seedType) : (a[k as keyof Site] as number | string)
    const bv = k === 'seedRank' ? seedOrder(b.seedType) : (b[k as keyof Site] as number | string)
    if (typeof av === 'string' || typeof bv === 'string') {
      return String(av).localeCompare(String(bv)) * S.sortDir
    }
    return ((av as number) - (bv as number)) * S.sortDir
  })
  return arr
}
const seedOrder = (t: SeedType): number =>
  ({ '8mer': 0, '7mer-m8': 1, '7mer-A1': 2, '6mer': 3 } as Record<string, number>)[t] ?? 4

function alignmentBlock(site: Site | undefined): string {
  if (!site) return '<p class="faint">Select a site.</p>'
  const a = site.alignment
  return `
    <pre class="aln">miRNA  3'  ${[...a.mirna].reverse().join('')}  5'
           ${[...a.bonds].reverse().join('')}
target 5'  ${[...a.target].reverse().join('')}  3'</pre>
    <div class="hint">Seed motif in target: <span class="mono">${esc(site.seedMotif)}</span>
    &middot; seed WC pairs ${site.seedWC}/7 &middot; &Delta;H ${site.dH.toFixed(1)} kcal/mol
    &middot; site ${site.from}&ndash;${site.to}</div>`
}

function architectureBlock(site: Site | undefined): string {
  if (!site) return '<p class="faint">Select a site.</p>'
  const a: Architecture = site.architecture
  const n = a.positions.length
  const cells = a.positions.map((p) => `
    <div class="arch-pos ${p.state === 'wc' ? 'wc' : p.state === 'gu' ? 'gu'
      : p.state === 'mismatch' ? 'mismatch' : 'unpaired'}"
      title="miRNA ${p.pos} ${p.base} — ${p.state}${p.target >= 0 ? ` vs target ${p.targetBase}` : ''}">
      <span class="n">${p.pos}</span>${p.base}</div>`).join('')

  const bands = REGIONS.filter((r) => r.from <= n).map((r) => {
    const to = Math.min(r.to, n)
    const w = (to - r.from + 1) * 24
    return `<div class="arch-band ${r.key}" style="flex:0 0 ${w - 2}px" title="${esc(r.note)}">${
      r.label}</div>`
  }).join('')

  const pct = Math.min(100, (a.threePrimeRun / 16) * 100)
  const tierLabel = a.threePrimeTier === 'strong' ? '≈ 7mer-m8 affinity'
    : a.threePrimeTier === 'detectable' ? '≈ 6mer affinity'
    : 'below the 10 nt functional threshold'

  return `
    <div class="arch-class">${esc(a.class)}</div>
    <div class="hint" style="margin-bottom:10px">${esc(a.rationale)}.</div>
    <div class="arch-ruler">${cells}</div>
    <div class="arch-bands">${bands}</div>

    <div class="arch-3p">
      <span class="small dim nowrap">3&prime; run (${THREE_PRIME_SPAN.from}&ndash;${THREE_PRIME_SPAN.to}):
        <strong class="mono">${a.threePrimeRun} nt</strong></span>
      <div class="arch-meter"><i style="width:${pct}%"></i>
        <span class="tick" style="left:${(THREE_PRIME_TIERS.detectable / 16) * 100}%"><span>10 nt</span></span>
        <span class="tick" style="left:${(THREE_PRIME_TIERS.strong / 16) * 100}%"><span>13 nt</span></span>
      </div>
      <span class="small ${a.threePrimeTier === 'none' ? 'faint' : 'dim'} nowrap">${tierLabel}</span>
    </div>

    <div class="table-wrap" style="max-height:none">
      <table><thead><tr>
        <th>Region</th><th>Positions</th><th class="num">WC</th><th class="num">G:U</th>
        <th class="num">Mismatch</th><th class="num">Longest run</th><th class="num">&Delta;G share</th>
      </tr></thead><tbody>
      ${a.regions.filter((r) => r.length > 0).map((r) => `
        <tr>
          <td>${r.label}${r.key === 'central' && r.wc >= 3 ? ' <span class="pill bad">disfavoured</span>' : ''}</td>
          <td class="mono">${r.from}&ndash;${r.to}</td>
          <td class="num">${r.wc}/${r.length}</td>
          <td class="num">${r.gu || '&ndash;'}</td>
          <td class="num">${r.mismatch || '&ndash;'}</td>
          <td class="num">${r.longestRun}</td>
          <td class="num">${r.dG.toFixed(2)}</td>
        </tr>`).join('')}
        <tr><td colspan="6" class="dim">helix initiation, terminal and loop terms</td>
            <td class="num">${a.helixTerms.toFixed(2)}</td></tr>
      </tbody></table>
    </div>
    ${a.caveats.map((c) => `<div class="note warn small">${esc(c)}</div>`).join('')}
    <div class="hint">Region definitions and thresholds: seed 2&ndash;8 (Lewis 2005),
    central 9&ndash;12 disfavoured (Schirle 2014; Nat Commun 2025),
    3&prime; supplementary 13&ndash;16 (Grimson 2007),
    contiguous 3&prime; run 11&ndash;23 with 10 nt and 13 nt affinity tiers (Hall &amp; Bartel,
    <em>NAR</em> 2025).</div>`
}

/* ---------------------------------------------------------- null */

function nullTab(): string {
  const r = S.nullResult
  if (!r) {
    return `<div class="empty"><div class="big">Null model not run</div>
      This is the tab that decides whether anything in the Sites tab means something.</div>`
  }
  const t = r.total
  const dir = t.z >= 0 ? 'more' : 'fewer'
  const verdict = t.pEnriched <= 0.05 ? 'enriched'
    : t.pDepleted <= 0.05 ? 'depleted' : 'indistinguishable from chance'
  const cls = verdict === 'enriched' ? 'badc' : verdict === 'depleted' ? 'good' : 'warnc'

  const sig = r.perMiRNA.filter((p) => p.q <= 0.1)

  return `
  <div class="kpis">
    <div class="kpi"><div class="k">Observed sites</div><div class="v">${t.observed}</div>
      <div class="d">canonical classes only</div></div>
    <div class="kpi"><div class="k">Null expectation</div><div class="v">${t.nullMean.toFixed(1)}</div>
      <div class="d">&plusmn; ${t.nullSd.toFixed(1)} SD, ${S.replicates} replicates</div></div>
    <div class="kpi ${cls}"><div class="k">z-score</div><div class="v">${t.z.toFixed(2)}</div>
      <div class="d">${dir} sites than chance</div></div>
    <div class="kpi ${cls}"><div class="k">Empirical p</div><div class="v">${t.pEnriched.toFixed(3)}</div>
      <div class="d">one-sided, enrichment</div></div>
  </div>

  <div class="note ${verdict === 'indistinguishable from chance' ? 'warn' : verdict === 'enriched' ? 'bad' : 'ok'}">
    <strong>Verdict:</strong> the observed site count is <strong>${verdict}</strong> under the
    ${modelName(r.model)} null (${S.replicates} replicates, seed ${S.rngSeed}, percentile
    ${t.percentile.toFixed(1)}).
    ${verdict === 'indistinguishable from chance'
      ? ' A sequence of this length and composition would be expected to contain about this many sites. ' +
        'Reporting the raw count as evidence of a designed or unusual property is not supported.'
      : ''}
  </div>

  <div class="card">
    <h2>Null distribution</h2>
    <div class="canvas-wrap"><canvas id="histCanvas"></canvas></div>
  </div>

  <div class="card">
    <h2>Per-miRNA enrichment</h2>
    <p class="sub">One test per ${S.collapseFamilies ? 'seed family' : 'miRNA'}, Benjamini&ndash;Hochberg across ${r.perMiRNA.length} tests.
    ${sig.length} miRNA${sig.length === 1 ? '' : 's'} at q &le; 0.10.</p>
    <div class="table-wrap"><table>
      <thead><tr>
        <th>miRNA</th><th class="num">Observed</th><th class="num">Null mean</th>
        <th class="num">z</th><th class="num">p</th><th class="num">q (BH)</th>
      </tr></thead>
      <tbody>${r.perMiRNA.slice(0, 300).map((p) => `
        <tr>
          <td class="mono">${esc(p.mirna)}</td>
          <td class="num">${p.observed}</td>
          <td class="num">${p.nullMean.toFixed(2)}</td>
          <td class="num">${p.z.toFixed(2)}</td>
          <td class="num">${p.pEnriched.toFixed(3)}</td>
          <td class="num">${p.q <= 0.1 ? `<strong>${p.q.toFixed(3)}</strong>` : p.q.toFixed(3)}</td>
        </tr>`).join('')}</tbody>
    </table></div>
  </div>`
}

const modelName = (m: string): string =>
  m === 'dinuc' ? 'dinucleotide-shuffle' : m === 'mono' ? 'mononucleotide-shuffle' : 'synonymous-recoding'

/* ---------------------------------------------------------- stoichiometry */

function stoichTab(): string {
  const st = S.stoich
  const r = analyseSponge({
    mirnaCopies: st.mirnaCopies,
    competitorCopies: st.competitorCopies,
    sitesPerCompetitor: st.sitesPerCompetitor,
    siteDGs: [st.dG],
    cellVolumeUm3: st.volume,
    threshold: st.threshold,
  })
  const need = copiesRequired(st.sitesPerCompetitor, st.threshold)
  const cls = r.verdict === 'above-threshold' ? 'badc' : r.verdict === 'near-threshold' ? 'warnc' : 'good'

  return `
  <div class="note">
    <strong>What this tab is for.</strong> Affinity alone cannot tell you whether an exogenous
    transcript sponges a miRNA — abundance decides it. Denzler <em>et al.</em>
    (<em>Mol Cell</em> 2016) titrated added target sites and measured where derepression of
    endogenous targets becomes detectable: ~0.9&ndash;2.8&times;10<sup>4</sup> added sites per cell in mESCs and
    &gt;2.1&times;10<sup>5</sup> in primary hepatocytes. Those thresholds exceed the miRNA copy number itself.
  </div>

  <div class="split">
    <div class="card">
      <h2>Inputs</h2>
      <div class="group"><label>miRNA copies per cell</label>
        <input type="number" id="st_mir" value="${st.mirnaCopies}">
        <div class="hint">${REFERENCE_MIRNA_ABUNDANCE.map((x) =>
          `<a href="#" data-mirref="${x.copies}">${x.copies.toLocaleString('en-US')}</a> ${esc(x.label)}`).join('<br>')}</div>
      </div>
      <div class="group"><label>Competitor (e.g. delivered mRNA) copies per cell</label>
        <input type="number" id="st_comp" value="${st.competitorCopies}"></div>
      <div class="group"><label>Sites for this miRNA per competitor molecule</label>
        <input type="number" id="st_sites" value="${st.sitesPerCompetitor}">
        ${S.sites.length ? `<div class="hint">Scan found
          ${S.sites.filter((x) => x.mirna === S.sites[0].mirna).length} site(s) for
          ${esc(S.sites[0].mirna)} in the loaded target.</div>` : ''}
      </div>
      <div class="group"><label>Site &Delta;G (kcal/mol)</label>
        <input type="number" id="st_dg" step="0.1" value="${st.dG}"></div>
      <div class="row">
        <div><label>Cell volume (&micro;m<sup>3</sup>)</label>
          <input type="number" id="st_vol" value="${st.volume}"></div>
        <div><label>Threshold reference</label>
          <select id="st_thr">
            <option value="esc"${st.threshold === 'esc' ? ' selected' : ''}>mESC</option>
            <option value="hepatocyte"${st.threshold === 'hepatocyte' ? ' selected' : ''}>hepatocyte</option>
          </select></div>
      </div>
    </div>

    <div class="card">
      <h2>Result</h2>
      <div class="kpis" style="grid-template-columns:1fr 1fr">
        <div class="kpi"><div class="k">Added sites / cell</div>
          <div class="v">${fmtSci(r.addedSites)}</div></div>
        <div class="kpi ${cls}"><div class="k">Fraction of threshold</div>
          <div class="v">${(r.thresholdRatio * 100).toFixed(1)}%</div>
          <div class="d">${esc(r.thresholdLabel)}</div></div>
        <div class="kpi"><div class="k">miRNA sequestered</div>
          <div class="v">${(r.fractionSequestered * 100).toFixed(1)}%</div>
          <div class="d">equilibrium occupancy</div></div>
        <div class="kpi"><div class="k">Copies needed</div>
          <div class="v">${fmtSci(need)}</div>
          <div class="d">to reach the threshold</div></div>
      </div>
      <div class="note ${r.verdict === 'below-threshold' ? 'ok' : r.verdict === 'near-threshold' ? 'warn' : 'bad'}">
        ${r.notes.map((n) => `<div style="margin-bottom:6px">${esc(n)}</div>`).join('')}
      </div>
    </div>
  </div>

  <div class="card">
    <h2>Titration</h2>
    <p class="sub">Free miRNA as the competitor accumulates. The dashed line is the measured
    derepression threshold, not a model output.</p>
    <div class="canvas-wrap"><canvas id="curveCanvas"></canvas></div>
  </div>`
}

/* ---------------------------------------------------------- 3D */

function modelTab(): string {
  const site = S.sites[S.selectedSite]
  return `
  <div class="card">
    <h2>Idealised A-form duplex</h2>
    <p class="sub">${site
      ? `${esc(site.mirna)} &middot; site ${site.from}&ndash;${site.to} &middot; ${site.duplex.pairs.length} base pairs`
      : 'No site selected — run a scan first.'}</p>
    <div class="viewer3d" id="v3dWrap"><canvas id="v3d"></canvas>
      <div class="hud">drag = rotate &middot; shift+drag = pan &middot; wheel = zoom</div></div>
    <div class="v3d-controls">
      <select id="v3dStyle" style="width:auto">
        <option value="ball-stick">Ball &amp; stick</option>
        <option value="backbone">Backbone trace</option>
        <option value="spacefill">Space fill</option>
      </select>
      <select id="v3dColor" style="width:auto">
        <option value="element">Colour by element</option>
        <option value="chain">Colour by strand</option>
        <option value="base">Colour by base</option>
      </select>
      <button class="sm" id="v3dSpin">Spin</button>
      <button class="sm" id="v3dReset">Reset view</button>
      <button class="sm" id="v3dPng">Save PNG</button>
      <button class="sm" id="v3dPdb">Download PDB</button>
    </div>
    <div class="note warn">
      <strong>Read this before using the coordinates.</strong> This is fibre-idealised Arnott A-RNA
      geometry (32.7&deg; twist, 2.81&nbsp;&Aring; rise, 15.8&deg; inclination, &minus;4.4&nbsp;&Aring; x-displacement)
      built procedurally from ring geometry. It is <em>not</em> energy-minimised and not
      experimentally determined; bulges and internal loops are extruded backbone rather than
      predicted conformations. Use it for illustration and as a starting structure — never as
      evidence about a binding geometry.
    </div>
  </div>`
}

/* ---------------------------------------------------------- methods */

function methodsTab(): string {
  return `
  <div class="card">
    <h2>Methods paragraph</h2>
    <p class="sub">Generated from the parameters actually used in this run. Copy it into a manuscript
    and a reviewer can reproduce the numbers.</p>
    <div class="methods" id="methodsText">${esc(methodsText())}</div>
    <div class="row" style="margin-top:12px;max-width:520px">
      <button class="sm" id="copyMethods">Copy</button>
      <button class="sm" id="dlMethods">Download .txt</button>
    </div>
  </div>

  <div class="card">
    <h2>Data export</h2>
    <div class="row" style="max-width:640px">
      <button class="sm" id="expCsv">Sites CSV</button>
      <button class="sm" id="expTsv">Sites TSV</button>
      <button class="sm" id="expJson">Full JSON</button>
      <button class="sm" id="expNull">Null draws CSV</button>
    </div>
    <div class="hint">JSON contains inputs, parameters, RNG seed, every site and the full null
    distribution, so the run is self-describing.</div>
  </div>

  <div class="card">
    <h2>Known limits — stated, not hidden</h2>
    <details class="acc"><summary>Thermodynamics</summary><div class="small dim">
      Turner 2004 nearest-neighbour parameters; intermolecular duplex only (stacks, bulges,
      internal loops, helix initiation, terminal AU/GU). Not modelled: dangling ends, coaxial
      stacking, tabulated 1&times;1/1&times;2/2&times;2 internal loops, terminal-mismatch tables.
      Energies are for the free RNA duplex and do not include the substantial contribution of
      Argonaute, which reshapes seed pairing thermodynamics.
    </div></details>
    <details class="acc"><summary>Accessibility</summary><div class="small dim">
      &Delta;G<sub>open</sub> is computed as MFE(site constrained unpaired) &minus; MFE(free) in a local
      window, following the RNAup definition, using a Zuker fold with a linear multiloop model.
      It is an approximation of ViennaRNA/RNAstructure, not a replacement, and is reported as a
      separate column rather than being folded silently into &Delta;G.
    </div></details>
    <details class="acc"><summary>Salt</summary><div class="small dim">
      Default output is at the Turner 1&nbsp;M standard state. The optional adjustment implements
      Owczarzy 2008 correctly via the 1/T<sub>m</sub> route, but that parameterisation was fitted to
      DNA duplexes and is an approximation for RNA.
    </div></details>
    <details class="acc"><summary>Statistics</summary><div class="small dim">
      Empirical p-values use the (r+1)/(n+1) correction and are bounded below by 1/(n+1); with 200
      replicates no p below 0.005 can be resolved. Multiple testing across miRNAs is controlled by
      Benjamini&ndash;Hochberg. The null models control composition, dinucleotide bias or the encoded
      protein — none of them control chromatin, expression or delivery.
    </div></details>
    <details class="acc"><summary>What a positive result would and would not mean</summary><div class="small dim">
      A significant enrichment says the sequence carries more seed matches than a matched random
      sequence. It does not establish binding, occupancy, or a biological effect. Binding needs
      AGO CLIP/CLASH or a reporter assay; effect needs the stoichiometry on the Stoichiometry tab
      plus a functional readout. MHV is a hypothesis generator with a built-in significance test,
      and it is designed to make it hard to skip that distinction.
    </div></details>
  </div>

  <div class="card">
    <h2>Provenance</h2>
    <table>
      <tbody>
        <tr><td>Version</td><td class="mono">MHV ${VERSION}</td></tr>
        <tr><td>Thermodynamic parameters</td><td class="mono">${PARAM_SET}</td></tr>
        <tr><td>miRNA database</td><td class="mono">miRBase 22.1 &mdash; ${allMiRNAs().length} mature sequences,
          ${Object.entries(organismCounts()).map(([k, v]) => `${k} ${v}`).join(', ')}</td></tr>
        <tr><td>RNG</td><td class="mono">mulberry32, seed ${S.rngSeed}</td></tr>
        <tr><td>Runs offline</td><td class="mono">yes &mdash; no network calls, no CDN dependencies</td></tr>
      </tbody>
    </table>
  </div>`
}

function methodsText(): string {
  const mirs = selectedMiRNAs()
  const r = S.nullResult
  const salt = S.sodium === 1
    ? 'at the Turner 1 M Na+ standard state'
    : `with a monovalent-salt adjustment to ${S.sodium} M Na+ (Owczarzy et al. 2008, applied via the 1/Tm relation; this parameterisation was fitted to DNA and is an approximation for RNA)`

  return `Prediction of miRNA binding sites and null-model comparison

Candidate miRNA binding sites in ${S.targetName} (${S.target.length} nt) were identified with
miRNA Hybrid Viewer ${VERSION} (MHV), which runs entirely client-side. Mature miRNA sequences
were taken from the bundled miRBase release 22.1 (Kozomara et al., NAR 2019); ${mirs.length}
miRNA${mirs.length === 1 ? '' : 's'} ${mirs.length === 1 ? 'was' : 'were'} screened.

Sites were called by exact seed complementarity to miRNA positions 2-7, then classified as
8mer, 7mer-m8, 7mer-A1 or 6mer following Bartel (Cell 2009); ${S.allowGU ? 'one G:U wobble was permitted within the seed' : 'G:U wobbles were not permitted within the seed'}.
Classes counted: ${S.minSeed.join(', ')}.
${S.collapseFamilies
  ? `miRNAs sharing a seed (positions 2-8) were collapsed to one representative before the statistical test, because family members such as miR-15a/15b/16/195/424/497 recognise an identical motif and counting them separately is pseudo-replication; ${selectedMiRNAs().length} miRNAs reduced to ${distinctSeeds(selectedMiRNAs())} distinct seeds.`
  : 'Every miRNA was tested separately, including family members that share a seed.'}

Hybridisation free energies were computed with a dynamic-programming intermolecular duplex model
(stacks, bulges and internal loops, helix initiation and terminal AU/GU penalties) over Turner
2004 nearest-neighbour parameters (Xia et al., Biochemistry 1998 for Watson-Crick stacks; NNDB
Turner 2004 tables for G:U), at 37 C ${salt}.
${S.accessibility
  ? 'Local target accessibility was estimated as dG_open = MFE(site constrained single-stranded) - MFE(unconstrained) in a +/-40 nt window (RNAup definition), using a Zuker fold with a linear multiloop model; dG_open is reported separately and added to dG only in the dG_total column.'
  : 'Structural accessibility was not computed for this run.'}
${S.cooperativity
  ? 'Sites separated by 8-40 nt received a -0.6 kcal/mol cooperativity bonus (Grimson et al., Mol Cell 2007).'
  : 'No cooperativity bonus was applied.'}

Statistical significance was assessed against a ${r ? modelName(r.model) : modelName(S.nullModel)} null
model with ${S.replicates} replicates (deterministic mulberry32 PRNG, seed ${S.rngSeed}).
${S.nullModel === 'dinuc'
  ? 'Null sequences preserve both mononucleotide and dinucleotide composition (Altschul & Erikson 1985).'
  : S.nullModel === 'synonymous'
  ? 'Null sequences were generated by resampling synonymous codons weighted by human codon usage, so every replicate encodes exactly the same polypeptide as the query; this asks whether the particular coding sequence chosen is unusual among all sequences that could encode the same protein.'
  : 'Null sequences preserve mononucleotide composition only.'}
Site counts in the query were compared with the null distribution to give a z-score and a
one-sided empirical p-value with the (r+1)/(n+1) correction. Per-miRNA p-values were corrected
for multiple testing by the Benjamini-Hochberg procedure.
${r ? `
Result: ${r.total.observed} sites observed versus a null expectation of ${r.total.nullMean.toFixed(1)}
+/- ${r.total.nullSd.toFixed(1)} (z = ${r.total.z.toFixed(2)}, empirical p = ${r.total.pEnriched.toFixed(3)},
percentile ${r.total.percentile.toFixed(1)}).` : ''}

Limitations. All predictions are sequence-based and do not model Argonaute, RNA-binding proteins,
subcellular localisation or nucleoside modification. A site count that exceeds the null indicates
sequence-level enrichment only; it is not evidence of binding, occupancy or a biological effect.
Whether a predicted interaction can matter quantitatively depends on stoichiometry, which MHV
evaluates separately against the measured derepression thresholds of Denzler et al.
(Mol Cell 2016): ~0.9-2.8x10^4 added target sites per cell in mESCs and >2.1x10^5 in primary
hepatocytes. Experimental validation requires AGO CLIP/CLASH or reporter assays.`
}

/* ============================================================ after render */

function afterRender(): void {
  if (S.tab === 'sites' && S.sites.length) {
    const c = document.querySelector<HTMLCanvasElement>('#trackCanvas')
    if (c) {
      drawSiteTrack(c, S.target.length, S.sites.slice(0, 400).map((s) => ({
        from: s.from, to: s.to, label: s.mirna,
        color: ({ '8mer': '#3fbf7f', '7mer-m8': '#6dc98f', '7mer-A1': '#b9c96d', '6mer': '#e0a33e' } as Record<string, string>)[s.seedType] ?? '#8e97a6',
      })))
    }
    document.querySelectorAll<HTMLElement>('th[data-sort]').forEach((th) => {
      th.onclick = () => {
        const k = th.dataset.sort as AppState['sortKey']
        S.sortDir = S.sortKey === k ? (S.sortDir === 1 ? -1 : 1) : 1
        S.sortKey = k
        renderContent()
      }
    })
    document.querySelectorAll<HTMLElement>('tr[data-site]').forEach((tr) => {
      tr.onclick = () => {
        const shown = sortedSites()[+tr.dataset.site!]
        S.selectedSite = S.sites.indexOf(shown)
        renderContent()
      }
    })
  }

  if (S.tab === 'null' && S.nullResult) {
    const c = document.querySelector<HTMLCanvasElement>('#histCanvas')
    if (c) drawNullHistogram(c, { observed: S.nullResult.observedTotal, nullDraws: S.nullResult.nullDraws })
  }

  if (S.tab === 'stoich') bindStoich()
  if (S.tab === 'model3d') bind3D()
  if (S.tab === 'methods') bindMethods()
}

function bindStoich(): void {
  const bind = (id: string, key: keyof AppState['stoich']) => {
    const el = document.querySelector<HTMLInputElement | HTMLSelectElement>(id)
    if (!el) return
    el.onchange = () => {
      const v = el.value
      ;(S.stoich as unknown as Record<string, unknown>)[key] =
        key === 'threshold' ? v : parseFloat(v)
      renderContent()
    }
  }
  bind('#st_mir', 'mirnaCopies'); bind('#st_comp', 'competitorCopies')
  bind('#st_sites', 'sitesPerCompetitor'); bind('#st_dg', 'dG')
  bind('#st_vol', 'volume'); bind('#st_thr', 'threshold')
  document.querySelectorAll<HTMLElement>('[data-mirref]').forEach((a) => {
    a.onclick = (e) => { e.preventDefault(); S.stoich.mirnaCopies = +a.dataset.mirref!; renderContent() }
  })

  const c = document.querySelector<HTMLCanvasElement>('#curveCanvas')
  if (!c) return
  const st = S.stoich
  const pts = []
  for (let e = 0; e <= 7; e += 0.1) {
    const copies = 10 ** e
    const r = analyseSponge({
      mirnaCopies: st.mirnaCopies, competitorCopies: copies,
      sitesPerCompetitor: st.sitesPerCompetitor, siteDGs: [st.dG],
      cellVolumeUm3: st.volume, threshold: st.threshold,
    })
    pts.push({ x: copies, y: 100 * (1 - r.fractionSequestered) })
  }
  drawCurve(c, pts, [
    { x: copiesRequired(st.sitesPerCompetitor, st.threshold), label: 'Denzler threshold', color: '#e0a33e' },
    { x: st.competitorCopies, label: 'your input', color: '#4da3ff' },
  ])
}

function bind3D(): void {
  const canvas = document.querySelector<HTMLCanvasElement>('#v3d')
  const wrap = document.querySelector<HTMLElement>('#v3dWrap')
  if (!canvas || !wrap) return
  viewer = new Viewer3D(canvas)
  const fit = () => viewer?.resize(Math.max(320, wrap.clientWidth || 900), 460)
  fit()
  requestAnimationFrame(fit)
  new ResizeObserver(fit).observe(wrap)

  const site = S.sites[S.selectedSite]
  if (site) {
    const lo = Math.max(0, site.anchor - site.mirnaSeq.length - 8)
    const window = S.target.slice(lo, Math.min(S.target.length, site.anchor + 9))
    viewer.setAtoms(buildDuplex({
      pairs: site.duplex.pairs, mirnaSeq: site.mirnaSeq, targetSeq: window,
    }))
  }

  $<HTMLSelectElement>('#v3dStyle').onchange = (e) => {
    viewer!.style = (e.target as HTMLSelectElement).value as 'ball-stick'; viewer!.draw()
  }
  $<HTMLSelectElement>('#v3dColor').onchange = (e) => {
    viewer!.colorBy = (e.target as HTMLSelectElement).value as 'element'; viewer!.draw()
  }
  $('#v3dSpin').onclick = () => viewer!.toggleSpin()
  $('#v3dReset').onclick = () => viewer!.resetView()
  $('#v3dPng').onclick = () => download('mhv-duplex.png', viewer!.snapshot(), true)
  $('#v3dPdb').onclick = () => {
    if (!site) return
    const lo = Math.max(0, site.anchor - site.mirnaSeq.length - 8)
    const win = S.target.slice(lo, Math.min(S.target.length, site.anchor + 9))
    const pdb = toPDB(buildDuplex({ pairs: site.duplex.pairs, mirnaSeq: site.mirnaSeq, targetSeq: win }),
      `MHV ${VERSION} idealised A-form duplex: ${site.mirna} on ${S.targetName}`)
    download('mhv-duplex.pdb', 'data:chemical/x-pdb;charset=utf-8,' + encodeURIComponent(pdb), true)
  }
}

function bindMethods(): void {
  $('#copyMethods').onclick = () => {
    navigator.clipboard.writeText(methodsText())
    const b = $('#copyMethods'); b.textContent = 'Copied'
    setTimeout(() => { b.textContent = 'Copy' }, 1200)
  }
  $('#dlMethods').onclick = () => downloadText('mhv-methods.txt', methodsText())
  $('#expCsv').onclick = () => downloadText('mhv-sites.csv', sitesTable(','))
  $('#expTsv').onclick = () => downloadText('mhv-sites.tsv', sitesTable('\t'))
  $('#expJson').onclick = () => downloadText('mhv-run.json', JSON.stringify(fullExport(), null, 2))
  $('#expNull').onclick = () => downloadText('mhv-null-draws.csv',
    'replicate,sites\n' + (S.nullResult?.nullDraws.map((d, i) => `${i + 1},${d}`).join('\n') ?? ''))
}

function sitesTable(sep: string): string {
  const head = ['miRNA', 'miRNA_seq', 'transcript', 'seed_type', 'from', 'to', 'seed_motif',
    'seed_WC', 'seed_GU', 'supp_3p', 'dG', 'dG_salt', 'dH', 'dG_open', 'dG_total',
    'cooperative', 'AU_pct', 'alignment_mirna', 'alignment_bonds', 'alignment_target']
  const rows = S.sites.map((s) => [
    s.mirna, s.mirnaSeq, s.transcript, s.seedType, s.from, s.to, s.seedMotif,
    s.seedWC, s.seedGU, s.supplementary3p, s.dG, s.dGSalt, s.dH,
    s.dGOpen ?? '', s.dGTotal, s.cooperative, s.auContent,
    s.alignment.mirna, s.alignment.bonds, s.alignment.target,
  ].join(sep))
  return [head.join(sep), ...rows].join('\n')
}

function fullExport(): unknown {
  return {
    tool: { name: 'miRNA Hybrid Viewer', version: VERSION, parameters: PARAM_SET },
    generated: new Date().toISOString(),
    input: { name: S.targetName, length: S.target.length, sequence: S.target },
    settings: {
      panel: S.panel, miRNAs: selectedMiRNAs().map((m) => m.name),
      seedClasses: S.minSeed, allowGUInSeed: S.allowGU,
      accessibility: S.accessibility, sodiumMolar: S.sodium,
      cooperativity: S.cooperativity,
      nullModel: S.nullModel, replicates: S.replicates, rngSeed: S.rngSeed,
    },
    sites: S.sites.map((s) => ({ ...s, duplex: undefined })),
    null: S.nullResult
      ? {
          model: S.nullResult.model,
          observed: S.nullResult.observedTotal,
          summary: S.nullResult.total,
          draws: S.nullResult.nullDraws,
          perMiRNA: S.nullResult.perMiRNA,
        }
      : null,
    methods: methodsText(),
  }
}

/* ============================================================ misc */

function fmtSci(x: number): string {
  if (!Number.isFinite(x)) return '&infin;'
  if (x >= 1e5 || (x > 0 && x < 0.01)) return x.toExponential(1)
  return Math.round(x).toLocaleString('en-US')
}

function downloadText(name: string, text: string): void {
  download(name, URL.createObjectURL(new Blob([text], { type: 'text/plain;charset=utf-8' })), true)
}

function download(name: string, url: string, revoke = false): void {
  const a = document.createElement('a')
  a.href = url
  a.download = name
  a.click()
  if (revoke && url.startsWith('blob:')) setTimeout(() => URL.revokeObjectURL(url), 1000)
}

function renderAll(): void { renderSidebar(); renderContent() }

/* ============================================================ boot */

$('#themeBtn').onclick = () => {
  const cur = document.documentElement.dataset.theme === 'light' ? 'dark' : 'light'
  document.documentElement.dataset.theme = cur
  localStorage.setItem('mhv-theme', cur)
  renderContent()
}
$('#aboutBtn').onclick = () => { S.tab = 'methods'; renderContent() }
document.documentElement.dataset.theme = localStorage.getItem('mhv-theme') ?? 'dark'
$('#versionLabel').textContent = `v${VERSION}`
$('#dbBadge').textContent = `miRBase 22.1 · ${allMiRNAs().length}`

renderAll()

export { translate, revComp }
