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

#let D = math.upright("D")

#let idx(elem, i) = $elem^((#i))$
