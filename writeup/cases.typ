#import "@preview/physica:0.9.8": *
#import "utils.typ": *

#let cases = json("cases.json")
#let orbits = cases.orbits

#let fmt(v) = {
  if v == 0 {
    "0"
  } else if calc.fract(v) == 0 and calc.abs(v) >= 1 and calc.abs(v) < 1e7 {
    str(v)
  } else {
    repr(v)
  }
}

#let cov-matrix(i) = {
  let m = cases.covariances.at(i).matrix
  table(
    columns: m.first().len(),
    stroke: none,
    inset: (x: 4pt, y: 3pt),
    align: center,
    ..m.flatten().map(fmt),
  )
}

Con el fin de evitar sobre-ajustar el método a un caso de estudio particular, estudiaremos tres casos con cierto realismo:

#list(..orbits.map(o => [#o.description (#o.name).]))

Tenemos los siguientes elementos MEE:

#{
  align(
    center,
    table(
      columns: (auto, auto, auto, auto),
      inset: 5pt,
      align: horizon,
      table.header([*Coord.*], ..orbits.map(o => [*#o.name*])),
      [p (km)], ..orbits.map(o => fmt(o.mee.at(0) / 1000)),
      [f], ..orbits.map(o => fmt(o.mee.at(1))),
      [g], ..orbits.map(o => fmt(o.mee.at(2))),
      [h], ..orbits.map(o => fmt(o.mee.at(3))),
      [k], ..orbits.map(o => fmt(o.mee.at(4))),
      [L (rad)], ..orbits.map(o => fmt(o.mee.at(5))),
    ),
  )
}

En cuanto a las incertidumbres, consideraremos a su vez tres casos. Con el fin de evitar repetirnos excesivamente, escribiremos estos casos en coordenadas RTN escaladas por el radio y velocidad orbital del punto de estudio, tal que

$
  Sigma = R S med overline(Sigma) med S^TT R^TT
$

siendo $R$ la matriz que lleva de ejes RTN a inerciales, $overline(Sigma)$ las matrices de la tabla que sigue y $S = diag(r, r, r, sqrt(mu / r), sqrt(mu / r), sqrt(mu / r))$ es la matriz de escala de cada caso de estudio. Por lo tanto, solo es necesario escribir tres matrices, que se pueden llevar fácilmente a cada caso de estudio. Tenemos:

$
  overline(Sigma)_1 & = script(lr((#cov-matrix(0)))), \
  overline(Sigma)_2 & = script(lr((#cov-matrix(1)))), \
  overline(Sigma)_3 & = script(lr((#cov-matrix(2)))).
$

#box[
  Los casos buscan representar, respectivamente:
  #list(..cases.covariances.map(o => o.description))
]

#let case-figure(i, j) = image(
  "img/orbitaluncertainty/case_" + str(i) + "_" + str(j) + ".pdf",
  width: 100%,
)

#figure(
  grid(
    columns: (1fr,) * 3,
    row-gutter: 8pt,
    column-gutter: 8pt,
    ..range(1, 4).map(i => range(1, 4).map(j => case-figure(i, j))).flatten(),
  ),
  caption: [Elipsoides de posición inicial y tras 10 minutos para cada caso orbital (filas: LEO, perigeo y apogeo) y cada matriz de covarianza (columnas 1, 2 y 3).],
)

En cualquier caso, el cuerpo central es la Tierra, asumiendo la constante gravitacional $mu = #fmt(cases.constants.mu) med "m"^3 "/s"^2$ y con perturbación gravitacional $J_2 = #fmt(cases.constants.j2)$.

Para los casos con rozamiento utilizaremos el modelo de atmósfera exponencial con densidad $rho(r) = rho_0 exp(-(r - r_0) / H)$ y coeficiente balístico $beta$, almacenando $log beta$ como variable de estado de forma que la distribución de $e^log(beta)$ no tenga masa negativa. Los parámetros del caso son muy exagerados, representando un momento de enorme actividad solar junto con un cuerpo con coeficiente balístico muy reducido. El objetivo es que el efecto sea apreciable en relativamente poco tiempo. Los parámetros son:

#align(
  center,
  table(
    columns: (auto, auto),
    inset: 7pt,
    align: horizon,
    table.header([*Parámetro*], [*Valor*]),
    [$rho_0$ (kg/m³)], fmt(cases.drag.rho0),
    [$r_0$ (m)], fmt(cases.drag.r0),
    [$H$ (m)], fmt(cases.drag.H),
    [$mu_(log beta)$], fmt(cases.drag.log_beta_mean),
    [$sigma^2_(log beta)$], fmt(cases.drag.log_beta_var),
  ),
)

=== Distribución de partida en MEE

Uno de los primeros problemas que surgen al estudiar la incertidumbre en coordenadas MEE es que la incertidumbre sobre la posición del objeto, generalmente, se da como una Gaussiana en coordenadas euclídeas. Por lo tanto, esta misma incertidumbre no es gaussiana en coordenadas MEE, y deberemos realizar algún tipo de transformación.

Los métodos basados en distribuciones gaussianas necesitan una media y matriz de covarianza de partida. Para este primer caso, una opción bastante razonable es aplicar los métodos STM y UT al mapa que nos lleva de coordenadas euclídeas a MEE.

Por otra parte, el método GVM parte de una distribución Gauss-Von Mises. En este caso, procederemos a partir de la gaussiana previamente obtenida, y obtendremos por ajuste de momentos la Gauss-Von Mises más cercana.

==== Distribución de partida usando STM

#align(
  center,
  table(
    columns: (auto, auto, auto, auto),
    inset: 5pt,
    align: horizon,
    table.header([*Caso*], [*Matriz 1*], [*Matriz 2*], [*Matriz 3*]),
    [LEO], [1], [1], [1],
    [Perigeo], [1], [1], [1],
    [Apogeo], [1], [1], [1],
  ),
)


==== Distribución de partida usando UT

Al contrario del método anterior, utilizar el método UT implica la elección de los valores $alpha$, $kappa$ y $beta$. En el caso de $beta$, ya que la distribución de partida es gaussiana, tomamos $beta = 2$, que es el valor óptimo #text(red)[TODO: fuente].

Estudiaremos la variación de $alpha$ y $kappa$ en los rangos $[0.0001, 1]$ y $[-3, 3]$ respectivamente, para cada caso.
