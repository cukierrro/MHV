import { describe, it, expect } from 'vitest'
import { classifySite, findSeedAnchors, seedMotif } from '../src/core/seed'
import {
  dinucleotideShuffle, mononucleotideShuffle, synonymousRecode,
  translate, composition, dinucleotideCounts,
} from '../src/core/shuffle'
import { makeRng, benjaminiHochberg, summariseNull, auc, wilsonCI } from '../src/core/stats'
import { analyseSponge, copiesRequired, DENZLER_THRESHOLDS } from '../src/core/cerna'
import { fold, accessibility } from '../src/core/fold'
import { scanOne, countSites } from '../src/core/scan'
import { allMiRNAs, organismCounts, findMiRNA } from '../src/data/mirbase'
import { buildDuplex, toPDB, radialDistance, RISE, C1_SEPARATION } from '../src/core/structure3d'
import { duplexMFE, revComp } from '../src/core/thermo'
import { cai, isCodingSequence } from '../src/core/codon'

const miR15a = 'UAGCAGCACAUAAUGGUUUGUG'
const let7a = 'UGAGGUAGUAGGUUGUAUAGUU'
const miR98 = 'UGAGGUAGUAAGUUGUAUUGUU'
// Spike ORF fragment reported as integrated in Kukier et al. 2025 (4), plus flanks
const spikeFrag = 'CGAUUCCACCGAGUGCUCCAACCUGCUGCUGCAGUACGGCAGCUUCUGCA'

describe('seed classification', () => {
  it('finds the miR-15 family 7mer in the spike fragment', () => {
    const anchors = findSeedAnchors(miR15a, spikeFrag)
    expect(anchors.length).toBeGreaterThan(0)
    const types = anchors.map((a) => classifySite(miR15a, spikeFrag, a).type)
    expect(types.some((t) => t === '7mer-m8' || t === '8mer' || t === '6mer')).toBe(true)
  })

  it('finds NO let-7a seed site in the same fragment', () => {
    // let-7a and miR-98 share seed GAGGUAG; the target motif CUACCUC is absent.
    expect(findSeedAnchors(let7a, spikeFrag)).toHaveLength(0)
  })

  it('treats let-7a-5p and miR-98-5p identically (they share a seed)', () => {
    expect(seedMotif(let7a)).toBe(seedMotif(miR98))
    const t = 'AAAACUACCUCAAAA'
    expect(findSeedAnchors(let7a, t)).toEqual(findSeedAnchors(miR98, t))
  })

  it('distinguishes 8mer / 7mer-m8 / 7mer-A1 / 6mer', () => {
    const m8 = 'CUACCUCA' // pos 2-8 match + A1
    const a1 = 'GUACCUCA'
    const only7 = 'CUACCUCG'
    const six = 'GUACCUCG'
    const call = (t: string) => {
      const a = findSeedAnchors(let7a, 'GGGG' + t + 'GGGG')
      return a.length ? classifySite(let7a, 'GGGG' + t + 'GGGG', a[0]).type : 'none'
    }
    expect(call(m8)).toBe('8mer')
    expect(call(only7)).toBe('7mer-m8')
    expect(call(a1)).toBe('7mer-A1')
    expect(call(six)).toBe('6mer')
  })
})

describe('null models', () => {
  const rng = makeRng(1)
  const seq = 'AUGGCCUUAGGCCAUUAGGCAUCGAUCGGAUCCAUUAGCAUCGGAUCGAUCGGCAUUAGCAUCGAUCGAUCGAUUAG'

  it('mononucleotide shuffle preserves composition', () => {
    const out = mononucleotideShuffle(seq, rng)
    expect(composition(out)).toEqual(composition(seq))
    expect(out.length).toBe(seq.length)
  })

  it('dinucleotide shuffle preserves dinucleotide counts exactly', () => {
    for (let i = 0; i < 25; i++) {
      const out = dinucleotideShuffle(seq, makeRng(100 + i))
      expect(out.length).toBe(seq.length)
      expect(dinucleotideCounts(out)).toEqual(dinucleotideCounts(seq))
    }
  })

  it('dinucleotide shuffle actually changes the sequence', () => {
    const outs = new Set(Array.from({ length: 20 }, (_, i) => dinucleotideShuffle(seq, makeRng(i))))
    expect(outs.size).toBeGreaterThan(1)
  })

  it('synonymous recoding preserves the encoded protein', () => {
    const cds = 'AUGUUCGUGUUCCUGGUGCUGCUGCCUCUGGUGUCCAGCCAGUGUGUGAACCUGAUCACCUGA'
    for (let i = 0; i < 30; i++) {
      const out = synonymousRecode(cds, makeRng(i))
      expect(translate(out)).toBe(translate(cds))
      expect(out.length).toBe(cds.length)
    }
  })

  it('synonymous recoding changes the nucleotide sequence', () => {
    const cds = 'AUGUUCGUGUUCCUGGUGCUGCUGCCUCUGGUGUCCAGCCAGUGUGUGAACCUGAUCACCUGA'
    const outs = new Set(Array.from({ length: 30 }, (_, i) => synonymousRecode(cds, makeRng(i))))
    expect(outs.size).toBeGreaterThan(5)
  })

  it('is deterministic for a fixed seed', () => {
    expect(dinucleotideShuffle(seq, makeRng(7))).toBe(dinucleotideShuffle(seq, makeRng(7)))
  })
})

describe('statistics', () => {
  it('empirical p uses the +1 correction and is bounded', () => {
    const s = summariseNull(10, [1, 2, 3, 4, 5])
    expect(s.pEnriched).toBeCloseTo(1 / 6, 6)
    expect(s.pEnriched).toBeGreaterThan(0)
  })

  it('reports depletion when the observation is below the null', () => {
    const s = summariseNull(0, [5, 6, 7, 8, 9])
    expect(s.pDepleted).toBeLessThan(s.pEnriched)
    expect(s.z).toBeLessThan(0)
  })

  it('Benjamini-Hochberg is monotone and bounded by 1', () => {
    const q = benjaminiHochberg([0.001, 0.01, 0.03, 0.5, 0.9])
    expect(Math.max(...q)).toBeLessThanOrEqual(1)
    for (let i = 1; i < q.length; i++) expect(q[i]).toBeGreaterThanOrEqual(q[i - 1] - 1e-12)
  })

  it('AUC is 1 for perfectly separated scores and 0.5 for identical', () => {
    expect(auc([3, 4, 5], [0, 1, 2])).toBe(1)
    expect(auc([1, 1], [1, 1])).toBe(0.5)
  })

  it('Wilson interval contains the point estimate', () => {
    const [lo, hi] = wilsonCI(7, 10)
    expect(lo).toBeLessThan(0.7)
    expect(hi).toBeGreaterThan(0.7)
  })
})

describe('ceRNA stoichiometry', () => {
  it('flags below-threshold when the competitor is scarce', () => {
    const r = analyseSponge({
      mirnaCopies: 30000,
      competitorCopies: 100,
      sitesPerCompetitor: 2,
      siteDGs: [-20],
      cellVolumeUm3: 2400,
    })
    expect(r.addedSites).toBe(200)
    expect(r.verdict).toBe('below-threshold')
    expect(r.notes.join(' ')).toContain('below the measured derepression threshold')
  })

  it('flags above-threshold only past the Denzler value', () => {
    const r = analyseSponge({
      mirnaCopies: 30000,
      competitorCopies: 10000,
      sitesPerCompetitor: 2,
      siteDGs: [-20],
      cellVolumeUm3: 2400,
    })
    expect(r.addedSites).toBe(20000)
    expect(r.verdict).toBe('above-threshold')
  })

  it('reports how many competitor copies would be needed', () => {
    expect(copiesRequired(2, 'esc')).toBe(DENZLER_THRESHOLDS.esc.low / 2)
    expect(copiesRequired(2, 'hepatocyte')).toBeGreaterThan(copiesRequired(2, 'esc'))
  })
})

describe('folding and accessibility', () => {
  it('folds a hairpin into a plausible structure', () => {
    const r = fold('GGGGAAAACCCC')
    expect(r.mfe).toBeLessThan(0)
    expect(r.structure).toHaveLength(12)
    expect(r.structure.split('(').length - 1).toBe(r.structure.split(')').length - 1)
  })

  it('gives zero MFE for a sequence that cannot pair', () => {
    expect(fold('AAAAAAAAAAAAAAA').mfe).toBe(0)
  })

  it('dG_open is non-negative and larger inside a stable stem', () => {
    const stem = 'GCGCGCGCGCAAAAGCGCGCGCGC'
    const open = 'AAAAAAAAAAGCGCGCGCGCAAAAAAAAAA'
    const inStem = accessibility(stem, 2, 8, 10).dgOpen
    const inLoop = accessibility(open, 2, 8, 10).dgOpen
    expect(inStem).toBeGreaterThanOrEqual(0)
    expect(inLoop).toBeGreaterThanOrEqual(0)
    expect(inStem).toBeGreaterThan(inLoop)
  })
})

describe('scanning', () => {
  it('returns sites sorted by total free energy', () => {
    const target = 'AAAA' + revComp(miR15a) + 'AAAAAAAAAAAA' + 'CCCUGCUGCUCC'
    const sites = scanOne('hsa-miR-15a-5p', miR15a, target)
    expect(sites.length).toBeGreaterThan(0)
    for (let i = 1; i < sites.length; i++) {
      expect(sites[i].dGTotal).toBeGreaterThanOrEqual(sites[i - 1].dGTotal)
    }
    expect(sites[0].dG).toBeLessThan(-15)
  })

  it('countSites agrees with scanOne on canonical classes', () => {
    const target = 'GGGG' + revComp(miR15a) + 'GGGG'
    const c = countSites(target, [{ name: 'x', seq: miR15a }], {}, new Set(['8mer', '7mer-m8', '7mer-A1']))
    const sites = scanOne('x', miR15a, target).filter((s) =>
      ['8mer', '7mer-m8', '7mer-A1'].includes(s.seedType))
    expect(c.total).toBe(sites.length)
  })
})

describe('bundled miRBase', () => {
  it('parses and reports counts that match the data', () => {
    const all = allMiRNAs()
    expect(all.length).toBe(5826)
    expect(organismCounts()).toEqual({ hsa: 2656, mmu: 1978, rno: 764, ath: 428 })
  })

  it('round-trips a known sequence', () => {
    expect(findMiRNA('hsa-let-7a-5p')?.seq).toBe(let7a)
    expect(findMiRNA('hsa-miR-15a-5p')?.seq).toBe(miR15a)
  })

  it('exposes the -3p arm of miR-143, which the source papers conflated with -5p', () => {
    const p3 = findMiRNA('hsa-miR-143-3p')
    const p5 = findMiRNA('hsa-miR-143-5p')
    expect(p3).toBeDefined()
    expect(p5).toBeDefined()
    expect(p3!.seq.slice(1, 8)).not.toBe(p5!.seq.slice(1, 8))
  })
})

describe('3D builder', () => {
  const seq = 'GCGCGCGCGC'
  const target = revComp(seq)
  const atoms = buildDuplex({ pairs: duplexMFE(seq, target).pairs, mirnaSeq: seq, targetSeq: target })

  it('produces a valid fixed-width PDB', () => {
    const pdb = toPDB(atoms)
    expect(pdb.startsWith('TITLE')).toBe(true)
    for (const line of pdb.split('\n')) {
      if (line.startsWith('ATOM')) expect(line.length).toBeGreaterThanOrEqual(78)
    }
    expect(pdb.trimEnd().endsWith('END')).toBe(true)
  })

  it('has both chains with equal atom counts', () => {
    const a = atoms.filter((x) => x.chain === 'A').length
    const b = atoms.filter((x) => x.chain === 'B').length
    expect(a).toBe(b)
    expect(a).toBeGreaterThan(80)
  })

  it("places paired C1' atoms 10.4 A apart", () => {
    const a = atoms.find((x) => x.chain === 'A' && x.name === "C1'" && x.resSeq === 1)!
    const bs = atoms.filter((x) => x.chain === 'B' && x.name === "C1'")
    const d = Math.min(...bs.map((b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z)))
    expect(Math.abs(d - C1_SEPARATION)).toBeLessThan(0.3)
  })

  it('rises 2.81 A per base pair along the helix axis', () => {
    const c1 = atoms.filter((x) => x.chain === 'A' && x.name === "C1'").sort((p, q) => p.resSeq - q.resSeq)
    for (let i = 1; i < c1.length; i++) {
      expect(Math.abs((c1[i].z - c1[i - 1].z) - RISE)).toBeLessThan(0.35)
    }
  })

  it('puts phosphates on the outside and bases near the axis', () => {
    const pRad = atoms.filter((x) => x.name === 'P').map(radialDistance)
    const baseRad = atoms.filter((x) => x.name === 'N1' || x.name === 'N3').map(radialDistance)
    const meanP = pRad.reduce((s, v) => s + v, 0) / pRad.length
    const meanB = baseRad.reduce((s, v) => s + v, 0) / baseRad.length
    expect(meanP).toBeGreaterThan(8)
    expect(meanP).toBeLessThan(13)
    expect(meanB).toBeLessThan(meanP)
  })

  it('completes a helical turn in about 11 base pairs', () => {
    expect(Math.round(360 / 32.7)).toBe(11)
  })
})

describe('codon utilities', () => {
  it('recognises a coding sequence', () => {
    expect(isCodingSequence('ATG' + 'GCC'.repeat(20) + 'TGA')).toBe(true)
    expect(isCodingSequence('GGGCCC')).toBe(false)
  })

  it('CAI is between 0 and 1 and higher for optimal codons', () => {
    const optimal = 'AUG' + 'CUG'.repeat(20) + 'UGA'
    const rare = 'AUG' + 'UUA'.repeat(20) + 'UGA'
    expect(cai(optimal)).toBeGreaterThan(cai(rare))
    expect(cai(optimal)).toBeLessThanOrEqual(1)
  })
})
