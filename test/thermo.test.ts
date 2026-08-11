import { describe, it, expect } from 'vitest'
import {
  STACK_DG, STACK_DH, DECLARED_STACK_KEYS, mirrorKey,
  HELIX_INIT_DG, TERMINAL_AU_DG,
} from '../src/core/params'
import {
  duplexMFE, helixDG, helixDH, revComp, saltAdjustDG, ka, renderAlignment,
} from '../src/core/thermo'

describe('nearest-neighbour parameter table', () => {
  it('is symmetric under 180-degree rotation (the invariant MHV v1 violated)', () => {
    for (const key of Object.keys(STACK_DG)) {
      expect(STACK_DG[mirrorKey(key)], `dG ${key} vs ${mirrorKey(key)}`).toBe(STACK_DG[key])
      expect(STACK_DH[mirrorKey(key)], `dH ${key} vs ${mirrorKey(key)}`).toBe(STACK_DH[key])
    }
  })

  it('covers all 21 legal stacks of the 6 pair types', () => {
    // 6 pair types x 6 pair types = 36 ordered stacks; rotation makes 21 unique.
    expect(Object.keys(STACK_DG).length).toBe(36)
    expect(DECLARED_STACK_KEYS.length).toBeLessThan(Object.keys(STACK_DG).length)
  })

  it('matches published Turner 2004 values at three spot checks', () => {
    expect(STACK_DG['GC/CG']).toBeCloseTo(-3.42, 2)
    expect(STACK_DH['CG/GC']).toBeCloseTo(-10.64, 2) // v1 had -14.88 here
    expect(STACK_DH['GC/CG']).toBeCloseTo(-14.88, 2) // v1 had -14.35 here
  })

  it('has the documented helix initiation and terminal AU penalty', () => {
    expect(HELIX_INIT_DG).toBe(4.09)
    expect(TERMINAL_AU_DG).toBe(0.45)
  })
})

describe('NNDB published worked examples', () => {
  // https://rna.urmc.rochester.edu/NNDB/rna_2004/rna_2004_watson_crick_helices.html
  it('self-complementary duplex 5-AGCGCU-3 gives dG37 = -7.94 kcal/mol', () => {
    expect(helixDG('AGCGCU', 'UCGCGA', true)).toBeCloseTo(-7.94, 2)
  })

  it('self-complementary duplex 5-AGCGCU-3 gives dH = -50.31 kcal/mol', () => {
    expect(helixDH('AGCGCU', 'UCGCGA')).toBeCloseTo(-50.31, 2)
  })

  it('non-self-complementary duplex 5-GCACG-3 gives dG37 = -6.04 kcal/mol', () => {
    expect(helixDG('GCACG', 'CGUGC')).toBeCloseTo(-6.04, 2)
  })

  it('non-self-complementary duplex 5-GCACG-3 gives dH = -43.75 kcal/mol', () => {
    expect(helixDH('GCACG', 'CGUGC')).toBeCloseTo(-43.75, 2)
  })
})

describe('duplexMFE', () => {
  const miR15a = 'UAGCAGCACAUAAUGGUUUGUG'

  it('REGRESSION: a perfectly complementary 22-mer is strongly stabilising', () => {
    // MHV v1 returned +1.78 kcal/mol here because of the mirrored target index.
    const res = duplexMFE(miR15a, revComp(miR15a))
    expect(res.empty).toBe(false)
    expect(res.dG).toBeLessThan(-30)
    expect(res.pairs.length).toBe(22)
  })

  it('agrees with the closed-form helix energy for a perfect duplex', () => {
    const target = revComp(miR15a)
    const mfe = duplexMFE(miR15a, target)
    // bottom strand written 3'->5' is the target reversed
    const bottom = [...target].reverse().join('')
    expect(mfe.dG).toBeCloseTo(helixDG(miR15a, bottom), 1)
  })

  it('is symmetric in its two arguments', () => {
    const t = 'GGCUCAACCUGCUGCUGCAGUACG'
    const ab = duplexMFE(miR15a, t)
    const ba = duplexMFE(t, miR15a)
    expect(ab.dG).toBeCloseTo(ba.dG, 6)
  })

  it('penalises mismatches instead of ignoring them', () => {
    const perfect = revComp(miR15a)
    // introduce a 3-nt central mismatch
    const mutated = perfect.slice(0, 9) + 'AAA' + perfect.slice(12)
    const a = duplexMFE(miR15a, perfect).dG
    const b = duplexMFE(miR15a, mutated).dG
    expect(b).toBeGreaterThan(a + 3) // v1 charged nothing for this
  })

  it('returns empty for a duplex with no favourable pairing', () => {
    expect(duplexMFE('AAAAAAAA', 'AAAAAAAA').empty).toBe(true)
  })

  it('handles a seed-only 7mer site without crashing', () => {
    const res = duplexMFE(miR15a, 'CCCCCUGCUGCUCCCCC')
    expect(res.empty).toBe(false)
    expect(res.dG).toBeLessThan(0)
  })
})

describe('salt adjustment', () => {
  it('is a no-op at the 1 M standard state', () => {
    expect(saltAdjustDG(-20, -150, 0.5, 1.0)).toBe(-20)
  })

  it('destabilises at physiological ionic strength', () => {
    const adj = saltAdjustDG(-20, -150, 0.5, 0.15)
    expect(adj).toBeGreaterThan(-20)
    expect(adj).toBeLessThan(-15) // magnitude stays physically plausible
  })
})

describe('derived quantities', () => {
  it('ka is the exponential of -dG/RT', () => {
    expect(Math.log(ka(-10))).toBeCloseTo(10 / (0.0019872 * 310.15), 6)
  })

  it('renders an alignment whose rows have equal length', () => {
    const res = duplexMFE('UAGCAGCACAUAAUGGUUUGUG', 'GGCUCAACCUGCUGCUGCAGUACG')
    const al = renderAlignment('UAGCAGCACAUAAUGGUUUGUG', 'GGCUCAACCUGCUGCUGCAGUACG', res)
    expect(al.mirna.length).toBe(al.target.length)
    expect(al.bonds.length).toBe(al.target.length)
  })
})
