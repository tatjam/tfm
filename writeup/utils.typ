// Copyright (C) 2026 José Antonio Mayo García
// SPDX-License-Identifier: GPL-3.0-or-later

#import "@preview/physica:0.9.8": *
#import "@preview/frame-it:1.2.0": *
#import "@preview/ctheorems:1.1.3": *

#let (example) = frame(kind: "example", "Ejemplo", blue.lighten(60%))
#let (note) = frame(
  kind: "note",
  "Nota",
  gray.lighten(50%),
)

#let theorem = thmbox("theorem", "Teorema", fill: rgb("#eeffee"))

#let corollary = thmplain(
  "corollary",
  "Corolario",
  base: "theorem",
  titlefmt: strong,
)

#let definition = thmbox(
  "definition",
  "Definición",
  inset: (
    x: 0em,
    top: 0em,
  ),
)

#let proof = thmproof("proof", "Demostración")


#let comp = math.class("binary", scale(70%, $circle$))

#let expec(body) = $#math.op($bb(E)$) lr([#body])$
#let econd(var, cond) = $#math.op($bb(E)$)lr([#var|#cond])$

#let cov = math.op("Cov")
#let iid = math.op("i.i.d.")

#let gauss = math.op($cal(N)$)
#let chisquare = $cal(χ)^2$
#let gvm = math.op($cal("GVM")$)

#let D = math.upright("D")

#let mahal(pt, dist) = $d_M (#pt, #dist)$
#let mahalvm(pt, dist) = $d_(M V M) (#pt, #dist)$

#let idx(elem, i) = $elem^((#i))$

#let fmt(v, sig: 4) = {
  if v == 0 {
    return "0"
  }
  let av = calc.abs(v)
  if calc.fract(v) == 0 and av >= 1 and av < 1e7 {
    return str(v)
  }
  if av >= 1e5 or av < 1e-3 {
    let exp = calc.floor(calc.log(av, base: 10))
    let mant = calc.round(v / calc.pow(10, exp), digits: sig - 1)
    if calc.abs(mant) >= 10 {
      mant = mant / 10
      exp = exp + 1
    }
    let mant-str = str(mant)
    if mant-str.contains(".") {
      let frac-len = mant-str.split(".").at(1).len()
      let missing = (sig - 1) - frac-len
      if missing > 0 {
        mant-str = mant-str + "0" * missing
      }
    } else if sig > 1 {
      mant-str = mant-str + "." + "0" * (sig - 1)
    }
    let exp-str = if exp < 0 { "-" + str(-exp) } else { str(exp) }
    return mant-str + "e" + exp-str
  }
  let dec = sig - 1 - calc.floor(calc.log(av, base: 10))
  return str(calc.round(v, digits: dec))
}
