// Copyright (C) 2026 José Antonio Mayo García
// SPDX-License-Identifier: GPL-3.0-or-later

#import "@preview/physica:0.9.8": *

#import "@preview/ilm:1.4.2": *
#import "../writeup/utils.typ": *
#import "@preview/ctheorems:1.1.3": *

#show: thmrules

#show: frame-style(kind: "example", styles.thmbox)
#show: frame-style(kind: "note", styles.thmbox)

#set text(lang: "es")
// #set text(font: "Noto Sans")
// #show math.equation: set text(font: "Fira Math", fallback: true)
#set quote(block: true)

#show figure: set block(breakable: true)

#show: ilm.with(
  title: [Notas sobre los métodos UT],
  author: "José Antonio Mayo García",
  bibliography: bibliography("../writeup/refs.bib"),
  figure-index: (enabled: true),
  table-index: (enabled: false),
  listing-index: (enabled: false),
  abstract: [],
  paper-size: "a4",
)

#set math.equation(numbering: "(1)")

#outline()

#pagebreak()
= El método UT

== Introducción

Consideremos que $x_k$ es el vector estado de un satélite, junto con los parámetros relevantes (su coeficiente de rozamiento, etc...) en el instante $t_k$. Consideramos, con el fin de simplificar el problema notacionalmente, que conocemos con exactitud las fuerzas que actuan sobre el satélite, de forma que

$
  x_(k + 1) = f(x_k).
$

Por otra parte, en realidad no podemos observar directamente el estado del satélite. Consideraremos que en un momento $k=0$, se obtuvo una o varias observaciones del satélite, y conocemos que la observación se comporta acorde a

$
  z(x) = x + w,
$

siendo $w$ una muestra de cierta distribución conocida ($cal(W)$), con media nula y matriz de covarianza conocida

$
  R = expec(w w^TT).
$

Entonces, para $n$ muestras $Z_0 = {idx(z_0, 1), ..., idx(z_0, n)}$ de $z(x_0)$,

$
  overline(Z_0) ≈ expec(z(x_0)) = x_0, \
  overline(cov)(Z_0, Z_0) ≈ cov(z(x_0), z(x_0)) = R,
$

dónde $cov(a, b) = expec((a - expec(a)) (b - expec(b))^TT)$. Las lineas sobre los símbolos representan estadísticas del muestreo.

Denominaremos $hat(x)_k$ a la distribución estadística que representa nuestro conocimiento sobre $x_k$, dado un cierto $z_0$. En el instante inicial, podemos aproximar los momentos iniciales como

$
  expec(hat(x)_0) = overline(Z_0) = mu_0, \
  cov(hat(x)_0, hat(x)_0) = 1/n overline(cov)(Z_0, Z_0) = P_0.
$

En general, para cada instante de tiempo posterior, denominaremos $mu_k$ a la media de nuestra estimación de la posición, y $P_k$ a su matriz de covarianza.

#example[Método de Monte Carlo (MC)][
  Conocido $mu_k$ y $P_k$ y asumiendo distribución normal, una forma de calcular $mu_(k+1)$ y $P_(k+1)$ es simplemente tomar un gran número de muestras $A_k = {idx(a_k, 1), idx(a_k, 2), ...}$ de la distribución $hat(x)_k$, y calcular $idx(a_(k+1), i) = f(idx(a_k, i))$, obteniendo el conjunto de muestras $A_(k+1)$.

  Para un gran número de muestras, $overline(A_(k+1)) ≈ mu_(k+1)$ y $overline(cov)(A_(k+1), A_(k+1)) ≈ P_(k+1)$.
]


#example[Matriz de transición de estado (STM)][

  El filtro EKF (Extended Kalman Filter) asume que la distribución de $hat(x)_k$ es gaussiana para todo $k$, y considera la expansión de Taylor de $f(mu_k)$ @julierNewMethodNonlinear2000

  $
    f(mu_k + ε) = f + J_f ε + O(ε²),
  $

  evaluando $f$ y su jacobiano de forma implícita en $mu_k$.

  Podemos entonces escribir, despreciando términos de orden 2 o superiores, y tomando $epsilon ~ gauss(0, P_k)$,

  $
    mu_(k+1) = expec(f(mu_k + ε)) = integral f(mu_k + epsilon) p(epsilon) dd(epsilon) ≈ \
    ≈ f integral p(epsilon) dd(epsilon) + J_f integral epsilon p(epsilon) dd(epsilon) = f(mu_k),
  $

  ya que $f(mu_k)$ y su jacobiano evaluado en $mu_k$ son constantes, y el valor esperado de $epsilon$ es nulo.

  Para la covarianza, primero consideramos

  $
    f(mu_k + epsilon) - expec(f(mu_k)) ≈ f + J_f ε - f = J_f ε,
  $

  por lo tanto

  $
    P_(k+1) = cov(f, f) = expec(J_f ε (J_f ε)^TT) = expec(J_f ε ε^TT J_f^TT),
  $

  y por linealidad

  $
    P_(k+1) = J_f expec(ε ε^TT) J_f^TT = J_f P_k J_f^TT.
  $

]



== La transformada "unscented" (UT)

Julier y Uhlmann @julierNewMethodNonlinear2000 introducen el método UT con el fin de ofrecer un método de estimación para sistemas no lineales que no requiera linealizarlos, proponiéndolo como una sustitución para los métodos basados en la matriz de transición de estados (STM) previamente introducida.

En los ejemplos anteriores hemos visto como el método EKF (o su propagador de incertidumbre, STM) ignora totalmente los términos de orden 2 o superior tanto en la media como la covarianza, lo que causa errores significativos si estas no linealidades son grandes. Además, el cálculo del Jacobiano puede ser complicado, o puede ser que trabajemos con un sistema que no admite fácil diferenciación.


=== Puntos Sigma

La idea del método UT es introducir una serie de $2n + 1$ puntos asociados a la distribución $hat(x)_k$.

Denominemos al conjunto de puntos $X_k = {idx(X_k, 0), idx(X_k, 1), ..., idx(X_k, 2n)}$, siendo $n$ el número de dimensiones del problema, asociados a una serie de escalares $W = {idx(W, 0), idx(W, 1), ..., idx(W, 2n)}$.

El punto $idx(X_k, 0)$ se fija en $μ_k$, mientras que el resto se situan en el elipsoide de Mahalanobis a través de alguna raiz cuadrada matricial $A_k = sqrt(P_k)$, tal que $P_k = A_k A_k^TT$ @julierNewMethodNonlinear2000:

$
  idx(X_k, i) = μ_k + sqrt(n + κ) thin [A_k]_i, \
  idx(X_k, i + n) = μ_k - sqrt(n + κ) thin [A_k]_i,
$

dónde $[A_k]_i$ se refiere a la columna $i$ de $A_k$, y $κ$ es un parámetro libre.

Para elegir los escalares, primero impongamos que los puntos tengan como media ponderada:

$
  sum_(i=0)^(2n) idx(W, i) idx(X_k, i) = μ_k,
$

además de que $W_i = W_(i + n)$,

$
  sum_(i=0)^(2n) idx(W, i) idx(X_k, i) = idx(W, 0) idx(X_k, 0) + sum_(i=1)^n idx(W, i) (idx(X_k, i) + idx(X_k, i+n)) = \
  = idx(W, 0) μ_k + 2 sum_(i = 1)^n idx(W, i) μ_k = μ_k sum_(i=0)^(2n) idx(W, i)
$

Por lo tanto concluimos que $sum_i idx(W, i) = 1$. No necesariamente imponemos pesos positivos, como discutiremos más adelante.

En cuanto al segundo requisito, este trata sobre la covarianza, que debe coincidir entre el conjunto de puntos y la distribución,

$
  sum_(i=0)^(2n) idx(W, i) (idx(X_k, i) - μ_k) (idx(X_k, i) - μ_k)^TT = P_k = \
  = 2 sum_(i=1)^n idx(W, i) ((sqrt(n + κ) thin [A_k]_i)(sqrt(n + κ) thin [A_k]_i)^TT) = \
  = 2 (n + κ) sum_(i = 1)^n idx(W, i) [A_k]_i [A_k]_i^TT.
$

Si además imponemos que todos los pesos de la anterior suma sean iguales,

$
  2 (n + κ) idx(W, 1) sum_(i=1)^n [A_k]_i [A_k]_i^TT = 2 (n + κ) idx(W, 1) A_k A_k^TT = 2 (n + κ) idx(W, 1) P_k = P_k.
$

Luego

$
  idx(W, 1) = 1 / (2(n+κ)) = idx(W, i) quad ("para" i > 0),
$

y

$
  idx(W, 0) = 1 - 2n / (2(n + κ)) = κ / (n + κ).
$

Notamos que $κ > -n$ para que los pesos estén bien definidos.



=== Propagación

Una vez construidos los puntos sigma, estos se utilizan para la propagación. Para ello, se computa un nuevo conjunto de puntos $Y_(k+1) = {idx(Y_(k+1), 0), idx(Y_(k+1), 1), ..., idx(Y_(k+1), 2n)}$ a través de

$
  idx(Y_(k+1), i) = f(idx(X_k, i)) quad ∀ i.
$

Con estos puntos, podemos proceder a construir una nueva estimación de la media

$
  hat(μ)_(k + 1) = sum_i idx(W, i) idx(Y_(k+1), i),
$

y de la covarianza

$
  hat(P)_(k+1) = sum_i idx(W, i) (idx(Y_(k+1), i) - hat(μ)_(k+1)) (idx(Y_(k+1), i) - hat(μ)_(k+1))^TT.
$

El método se puede continuar utilizando, regenerando los puntos sigma a partir de la nueva media y covarianza. En un método de Kalman completo, se realizaría el ajuste de ambos con las nuevas mediciones antes de proceder.


= El fallo del método UT tras segmentos secuenciales

Consideremos un modelo muy sencillo de tan solo dos variables, $x = mat(a, θ)^TT$, con dinámica

#let dt = $Δ t$

$
  x_(k+1) = mat(a_(k+1); theta_(k+1)) = mat(a_k; θ_k + ω(a_k) dt).
$

Notamos que $a_k$ permanece constante, es decir, $a_k = a_0$.

== Forma cerrada para la media y covarianza del problema

Nombraremos, en general

$
  μ_k = mat(idx(μ_k, a); idx(μ_k, θ)), \
  P_k = mat(idx(P_k, a a), idx(P_k, a θ); idx(P_k, a θ), idx(P_k, θ θ)) = mat(cov(a_k, a_k), cov(a_k, θ_k); cov(a_k, θ_k), cov(θ_k, θ_k))
$

a la media y matriz de covarianza de la distribución (que no necesariamente va a ser normal).

Consideremos ahora la media y covarianza de las sucesivas aplicaciones de $f$. Los componentes de la media son sencillos de escribir por linealidad,

$
  idx(μ_(k+1), a) = expec(a_(k+1)) = expec(a_k) = idx(μ_k, a), \
  idx(μ_(k+1), θ) = expec(θ_(k+1)) = expec(θ_k + ω(a_k) dt) = idx(μ_k, θ) + dt expec(ω(a_0)) = \
  = idx(μ_k, θ) + m dt.
$

Dónde hemos definido la constante $m = expec(ω(a_0))$.

El término en $a$ de la covarianza es también sencillo, y se mantiene constante,

$
  idx(P_(k+1), a a) = cov(a_(k+1), a_(k+1)) = cov(a_k, a_k) = idx(P_k, a a) = idx(P_0, a a).
$

El término cruzado se puede escribir usando la bilinealidad de la covarianza como

$
  idx(P_(k+1), a θ) & = cov(a_(k+1), θ_(k+1)) = cov(a_k, θ_k + ω(a_k) dt) = \
  & = cov(a_k, θ_k) + dt cov(a_k, ω(a_k)) = \
  & = idx(P_k, a θ) + dt cov(a_0, ω(a_0)) = idx(P_k, a θ) + c dt
$

Dónde denominamos a la constante $cov(a_0, ω(a_0)) = c$.

De forma similar el término en $theta$ queda

$
  idx(P_(k+1), θ θ) & = cov(θ_(k+1), θ_(k+1)) = cov(θ_k + ω(a_k) dt, θ_k + ω(a_k) dt) = \
  & = cov(θ_k + ω(a_k) dt, θ_k) + dt cov(θ_k + ω(a_k) dt, ω(a_k)) = \
  & = cov(θ_k, θ_k) + 2 dt cov(θ_k, ω(a_k)) + dt^2 cov(ω(a_k), ω(a_k)) = \
  & = idx(P_k, θ θ) + 2 dt cov(θ_k, ω(a_0)) + dt^2 cov(ω(a_0), ω(a_0)) = \
  & = idx(P_k, θ θ) + 2 dt cov(θ_k, ω(a_0)) + V dt^2.
$

Dónde denominamos a la constante $cov(ω(a_0), ω(a_0)) = V$.

Notamos que
$
  cov(θ_k, ω(a_0)) = cov(θ_(k-1) + ω(a_(k-1)) dt, ω(a_0)) = \
  = cov(θ_(k-1), ω(a_0)) + dt cov(ω(a_0), ω(a_0)) = cov(θ_(k-1), ω(a_0)) + V dt.
$

Luego

$
  cov(θ_k, ω(a_0)) = cov(θ_0, ω(a_0)) + V med k dt = d + V med k dt \
$

dónde denominamos a la constante $d = cov(θ_0, ω(a_0))$. Podemos entonces escribir

$
  idx(P_(k+1), θ θ) = idx(P_k, θ θ) + 2 dt (d + V med k dt) + V dt^2 = \
  = idx(P_k, θ θ) + 2d med dt + V dt^2 + 2 V k dt^2.
$

Notamos entonces que

$
  idx(P_k, θ θ) = idx(P_0, θ θ) + sum_(j=0)^(k-1) 2d med dt + V dt^2 + 2 V j dt^2 = \
  = idx(P_0, θ θ) + 2d med k dt + V med k dt^2 + 2V med dt^2 sum_(j=0)^(k-1) j.
$

Usando la célebre suma de Gauss, $sum_(j=0)^(k-1) j = k (k-1) / 2$, podemos escribir

$
  idx(P_k, θ θ) = idx(P_0, θ θ) + 2d med k dt + V med k dt^2 + V med dt^2 (k^2 - k) = \
  = idx(P_0, θ θ) + 2d med k dt + V med (k dt)^2.
$

Agrupando todas las sumas obtenemos los valores exactos de $μ$ y $P$ en cada paso,

$
  μ_k & = μ_0 + mat(0; m) k dt, \
  P_k & = P_0 + mat(0, c; c, 2d) k dt + mat(0, 0; 0, V) (k dt)^2.
$


== La aproximación errónea del remuestreo

Asumamos, de forma errónea, que la distribución es Gaussiana multivariable en todos los pasos. Esto nos permite aplicar el lema de Stein a la expresión $cov(θ_k, ω(a_0))$, ignorando la linealidad de la actualización de $θ$ en este modelo simplificado. Entonces, de forma general, podríamos escribir

$
  cov(a_0, ω(a_0)) = c & = idx(P_k, a a) expec(ω'(a_0)) quad "y" \
      cov(θ_k, ω(a_0)) & = idx(P_k, a θ) expec(ω'(a_0)),
$

luego podemos escribir

$
  cov(θ_k, ω(a_0)) = idx(P_k, a θ) / idx(P_k, a a) c.
$

Entonces

$
  idx(tilde(P)_(k+1), θ θ) = idx(P_k, θ θ) + 2 dt cov(θ_k, ω(a_0)) + V dt^2 \
  = idx(tilde(P)_k, θ θ) + 2 c dt idx(P_k, a θ) / idx(P_k, a a) + V dt^2 = \
  = idx(tilde(P)_k, θ θ) + 2 c dt (idx(P_0, a θ) + c k dt) / idx(P_0, a a) + V dt^2,
$

realizando la suma

$
  idx(tilde(P)_k, θ θ) & = idx(P_0, θ θ) + V k dt^2
  + (2 c dt) / idx(P_0, a a) sum_(j=0)^(k-1) (idx(P_0, a θ) + c j dt) = \
  & = idx(P_0, θ θ) + V k dt^2
  + (2 c dt) / idx(P_0, a a) (k idx(P_0, a θ) + c dt k (k-1) / 2) = \
  & = idx(P_0, θ θ) + 2 d k dt + c^2 / idx(P_0, a a) k (k-1) dt^2 + V k dt^2.
$

Notamos que asumir la distribución gaussiana comete un error respecto al método exacto, tras simplificar, de

$
  idx(P_k, θ θ) - idx(tilde(P)_k, θ θ) = k (k - 1) dt^2 (V - c^2 / idx(P_0, a a)).
$

Consideremos ahora la expresión

$
  V - c^2 / idx(P_0, a a) = cov(ω(a_0), ω(a_0)) - cov(a_0, ω(a_0))^2 / cov(a_0, a_0).
$

Por Cauchy-Schwarz,

$
  cov(a_0, ω(a_0))^2 <= cov(a_0, a_0) med cov(ω(a_0), ω(a_0)), \
  cov(a_0, ω(a_0))^2 / cov(a_0, a_0) <= cov(ω(a_0), ω(a_0)), \
  V - c² / idx(P_0, a a) >= 0
$

ya que $cov(a_0, a_0) > 0$. Concluimos por tanto que asumir la distribución Gaussiana nunca va a sobrestimar la covarianza real en el término $idx(P_k, θ θ)$.

#example[Experimento numérico de la degradación por remuestreo][
  Consideremos el sistema particular $ω(a) = sqrt(1 / e^(3 a))$, con $μ_0 = mat(ν; 0)$ y $P_0 = mat(η, 0; 0, 0.01)$, donde

  $
    η = ln(1 + 5 / 95^2), quad ν = ln(95) - η/2,
  $

  de modo que $a_0$ sea normal y $e^(a_0)$ tiene media $95$ y varianza $5$. Estos valores se han elegido de forma que

  $
    sqrt((G M_♁) / (7000"km")^3) ≈ expec(sqrt(1 / e^(3 a_0)))
  $

  siendo $G M_♁$ el parámetro gravitacional de la Tierra, de forma que el problema sea algo representativo de un caso de órbita circular LEO.

  La solución es exacta y se obtiene integrando las expresiones:

  $
    m = expec(ω(a_0)) = exp(-3/2 idx(μ_0, a) + 9/8 idx(P_0, a a)) ≈ 1.08110 ⋅ 10^(-3),
  $

  $
    c = cov(a_0, ω(a_0)) = -3/2 idx(P_0, a a) m ≈ -8.98172 ⋅ 10^(-7),
  $

  $
    V = cov(ω(a_0), ω(a_0)) = exp(-3 idx(μ_0, a) + 9/2 idx(P_0, a a)) - m^2 ≈ 1.45743 ⋅ 10^(-9),
  $

  $
    d = cov(θ_0, ω(a_0)) = -3/2 idx(P_0, a θ) m = 0.
  $

  En efecto,

  $
    V - c^2 / idx(P_0, a a) = V - 9/4 idx(P_0, a a) m^2 ≈ 9.07929 ⋅ 10^(-13) > 0,
  $

  por lo que se cumple estrictamente la desigualdad de Cauchy-Schwarz. La comparación con un UT secuencial se muestra en la @fig:ut_degradation. Notamos que el método UT *no utiliza el lema de Stein directamente*, simplemente aproxima las cantidades, que nosotros hemos calculado analíticamente, mediante cuadratura. Pero, en ambos casos, se pierde información sobre los momentos de orden superior a 2, y por ello resultan comparables.

  #figure(
    image("ut/theta_theta_covariance.svg", width: 95%),
    caption: [Subestimación de la covarianza $idx(P_k, θ θ)$ respecto a la forma cerrada exacta para el ejemplo numérico con $Δ t = 1$ (escala log-log). Se comparan la aproximación gaussiana de Stein, el UT secuencial ($κ = 1$, $n + κ = 3$) y el UT sin remuestreo (propagación directa de $0$ a $k$ con $κ = 1$). Todos subestiman; se aprecia como el UT sin remuestreo consigue los mejores resultados, y el UT secuencial prácticamente replica la aproximación Gaussiana de Stein.],
  ) <fig:ut_degradation>

]


= El fallo del método UT por realimentación de la covarianza

== Construcción de un mapa simplético representativo

Consideremos ahora, con el fin de construir un mapa simplético asimilable al problema de Kepler, un Hamiltoniano separable del tipo

$
  H(a, θ) = H_0 (a) + V(θ),
$

siendo $V(θ)$ un potencial suave y $H_0 '(a) = ω(a)$ cierta función. Definimos la fuerza adicional

$
  u(θ) = -V'(θ).
$

Si bien este sistema completo no tiene solución analítica para escribir en forma de "paso", consideremos la separación del Hamiltoniano en dos. Primero el primer término,

$
  H_a (a) & = H_0 (a), & \
  a_a '(t) & = -pdv(H_a, θ) = 0 & quad => & a_a (t) = a_0, \
  θ_a '(t) & = pdv(H_a, a) = ω(a(t)) = ω(a_0) & quad => & θ_a (t) = θ_0 + t ω(a_0).
$

Y luego el segundo

$
  H_θ (θ) & = V(θ), & \
  θ_θ '(t) & = pdv(H_θ, a) = 0 & quad => & θ_θ (t) = θ_0, \
  a_θ '(t) & = -pdv(H_θ, θ) = -V'(θ(t)) = u(θ(t)) & quad => & a_θ (t) = a_0 + t u(θ_0).\
$

Escritos ambos en forma de mapa,

$
  φ_a mat(a; θ) = mat(a; θ + dt ω(a)), \
  φ_θ mat(a; θ) = mat(a + dt u(θ); θ),
$

luego la composición $φ = φ_a ∘ φ_θ$ queda

$
  φ mat(a_k; θ_k) = mat(a + dt u(θ); θ + dt med ω(a + dt u(θ))),
$

Que escribimos en forma de mapa iterado como $x_(k+1) = F(x_k)$, en sus componentes

$
  a_(k+1) = idx(F, a) (a_k, θ_k) = a_k + dt med u(θ_k), \
  θ_(k+1) = idx(F, θ) (a_k, θ_k) = θ_k + dt med ω(a_(k+1)).
$

Este mapa, por construcción, es simplético (en 2D, es suficiente que conserve áreas), ya que su Jacobiano tiene por determinante la unidad,

$
  mat(delim: "|", 1, dt med u'(θ_k); dt med ω'(a_(k+1)), 1 + dt^2 med u'(θ_k) ω'(a_(k+1))) = \
  = 1 + dt^2 med u'(θ_k) ω'(a_(k+1)) - dt^2 med u'(θ_k) ω'(a_(k + 1)) = 1.
$

== Perturbación alrededor de la trayectoria nominal

#let pert(xx) = $xx^*$

Sea $x_k = mat(a_k; θ_k)$ la trayectoria nominal, que satisface $x_(k+1) = F(x_k)$. Denotemos con $pert(x_k)$ a la perturbación respecto de esta trayectoria nominal, de forma que $x_k + pert(x_k)$ sea otra trayectoria,

$
  pert(x_k) = mat(pert(a_k); pert(θ_k)).
$

Entonces la perturbación satisface

$
  pert(x_(k+1)) = F(x_k + pert(x_k)) - F(x_k).
$

Asumiendo que $pert(x_k)$ es una perturbación pequeña, podemos escribir la expansión de Taylor de $F$ alrededor de $x_k$. En componentes, sobreviven los términos

$
  pert(a_(k+1)) = nabla idx(F, a)^TT pert(x_k) + 1/2 pert(x_k)^TT H_idx(F, a) pert(x_k) + O(norm(pert(x_k))^3), \
  pert(θ_(k+1)) = nabla idx(F, θ)^TT pert(x_k) + 1/2 pert(x_k)^TT H_idx(F, θ) pert(x_k) + O(norm(pert(x_k))^3),
$

siendo $nabla f$ el vector gradiente y $H_f$ la matriz Hessiana de $f: ℝ^2 -> ℝ$, todo evaluado en $(a_k, θ_k)$. Por claridad notacional, escribimos

$
  J_k = mat(
    pdv(idx(F, a), a), pdv(idx(F, a), θ);
    pdv(idx(F, θ), a), pdv(idx(F, θ), θ)
  ),\
  Q_k (pert(x_k)) = mat(
    idx(Q_k, a)(pert(x_k));
    idx(Q_k, θ)(pert(x_k))
  ) = mat(
    1/2 pert(x_k)^TT H_idx(F, a) pert(x_k);
    1/2 pert(x_k)^TT H_idx(F, θ) pert(x_k)
  )
$

de nuevo con las derivadas y Hessiano evaluados en $(a_k, θ_k)$. Notamos que $det J_k = 1$ por la construcción del mapa. Con esta notación, podemos escribir

$
  pert(x_(k+1)) = J_k pert(x_k) + Q_k (pert(x_k)) + O(norm(pert(x_k))^3).
$


== Estadísticas de la perturbación

Asumamos que $pert(x_k)$ es una variable aleatoria, de cualquier distribución, con media
$
  pert(μ_k) =
  mat(
    idx(pert(μ_k), a);
    idx(pert(μ_k), θ)
  ) = mat(
    expec(pert(a_k));
    expec(pert(θ_k))
  ),
$

y matriz de covarianza

$
  pert(P_k) =
  mat(
    idx(pert(P_k), a a), idx(pert(P_k), a θ);
    idx(pert(P_k), a θ), idx(pert(P_k), θ θ)
  ) = mat(
    cov(pert(a_k), pert(a_k)), cov(pert(a_k), pert(θ_k));
    cov(pert(a_k), pert(θ_k)), cov(pert(θ_k), pert(θ_k))
  ).
$

=== Media

Tomando el valor esperado,

$
  expec(pert(x_(k+1))) = J_k expec(pert(x_k)) + expec(Q_k (pert(x_k))) + O(expec(norm(pert(x_k))^3)).
$

El Jacobiano actúa linealmente y por ello se puede extraer de la media, pero es necesario expandir el término cuadrático (ver `taylor_expansion.py`), obteniendo

$
  idx(Q_k, a)(pert(x_k)) & = (dt u''(θ_k))/2 pert(θ_k)^2 \
  idx(Q_k, θ)(pert(x_k)) & = (dt^3 (u'(θ_k))^2 ω''(a_(k+1)) pert(θ_k)^2) / 2 \
                         & + dt^2 u'(θ_k) pert(a_k) pert(θ_k) ω''(a_(k+1)) \
                         & + (dt^2 u''(θ_k) ω'(a_(k+1)) pert(θ_k)^2) / 2 \
                         & + (dt pert(a_k)^2 ω''(a_(k+1))) / 2.
$

Apreciamos como la mayoría de los términos son constantes ante el valor esperado, pero necesitamos expandir los términos cuadráticos en $pert(x_k)$. Para ello, utilizamos la identidad $cov(x, y) = expec(x y) - expec(x) expec(y)$, para obtener

$
  expec(pert(a_k)^2) = cov(pert(a_k), pert(a_k)) + expec(pert(a_k))^2 = idx(pert(P_k), a a) + idx(pert(μ_k), a)^2,\
  expec(pert(θ_k)^2) = cov(pert(θ_k), pert(θ_k)) + expec(pert(θ_k))^2 = idx(pert(P_k), θ θ) + idx(pert(μ_k), θ)^2,\
  expec(pert(a_k) pert(θ_k)) = cov(pert(a_k), pert(θ_k)) + expec(pert(a_k)) expec(pert(θ_k)) = idx(pert(P_k), a θ) + idx(pert(μ_k), a) idx(pert(μ_k), θ).
$

Simplificando (ver `statistics.py`), podemos escribir la media hasta segundo orden

$
  pert(μ_(k+1)) &= J_k pert(μ_k) + (dt u''(θ_k))/2 idx(S_k, θ θ) mat(1; dt ω'(a_(k+1)))\
  &+ (dt ω''(a_(k+1))) / 2 (v_k^TT S_k v_k) mat(0; 1) + O(expec(norm(pert(x_k))^3))
$

dónde

$
  v_k = nabla idx(F, a) = mat(pdv(idx(F, a), a); pdv(idx(F, a), θ)) = mat(1; dt u'(θ_k)),\
  S_k = pert(P_k) + pert(μ_k) pert(μ_k)^TT.
$

// Parámetros compartidos con los scripts de `notes/ut/` (ver `ut/params.json`).
#let model = json("ut/params.json")
#let K = model.at("K")
#let mean_radius = model.at("mean_radius")
#let nom_a = model.at("a0")
#let nom_theta = model.at("theta0")
#let pk = model.at("P_k")
#let pk00 = pk.at(0).at(0)
#let pk01 = pk.at(0).at(1)
#let pk10 = pk.at(1).at(0)
#let pk11 = pk.at(1).at(1)

#pagebreak()

#example[Visualización de la propagación de la media][
  Con el fin de garantizar la intuición, podemos ofrecer una interpretación visual de cada término. Para ello, utilizaremos el mapa particular con

  $
    ω(a) = sqrt(1 / e^(3a)), \
    u(θ) = #K sin(θ),
  $

  tal que

  $
    idx(F, a)(a_k, θ_k) = a_k + #K dt sin(θ_k),\
    idx(F, θ)(a_k, θ_k) = θ_k + dt sqrt(1 / e^(3 a_(k+1))).
  $

  Podemos empezar con la visualización del término lineal $J_k pert(μ_k)$. Consideremos una familia de distribuciones normales tal que $norm(pert(μ_k)) = #mean_radius$ y $pert(P_k) = mat(#pk00, #pk01 ; #pk10, #pk11)$. La trayectoria nominal está en $x_k = mat(#nom_a, #nom_theta)^TT$. Podemos entonces dibujar el lugar de $pert(μ_(k+1))$, usando Monte Carlo, y la aproximación truncada a primer orden (tan solo $pert(μ_(k+1)) = J_k pert(μ_k)$):

  #figure(
    image("ut/linear_step.svg", width: 95%),
    caption: [Propagación de la media exacta y su aproximación de primer orden.],
  ) <fig:linear_step>

  Ahora, para la distribución cuya media se marca en la figura consideremos los términos cuadráticos. La matriz $S_k$ es el tensor de momentos de orden 2 brutos tomados respecto a la trayectoria nominal. Para cualquier vector $u$, $u^T S_k u = expec((u^TT pert(x_k))^2)$ representa la distancia al cuadrado media de las muestras proyectadas en la dirección $u$.

  Por su parte, El vector $v_k$ apunta en la dirección de máximo crecimiento de $idx(F, a)$. Por lo tanto, $v_k^TT S_k v_k$ aproxima el error cuadrático medio cometido en $idx(F, a)$ respecto a la trayectoria nominal. Algebraicamente,

  $
    expec(δ idx(F, a)^2) ≈ expec((v_k^TT pert(x_k))^2) = expec((v_k^TT pert(x_k))(v_k^TT pert(x_k))^TT) = \
    expec(v_k^TT pert(x_k) pert(x_k)^TT v_k) = v_k^TT expec(pert(x_k) pert(x_k)^TT) v_k = v_k^TT S_k v_k
  $

  #figure(
    image("ut/ellipsoid_projection.svg", width: 95%),
    caption: [El covector $v_k$ es perpendicular a las líneas de nivel de $idx(F, a)$. La magnitud $sqrt(v_k^TT S_k v_k)$ es proporcional a la separación entre las dos tangentes al elipsoide.],
  ) <fig:ellipsoid_projection>

  Por lo tanto, podemos entender el término

  $
    (dt ω''(a_(k+1))) / 2 (v_k^TT S_k v_k) mat(0; 1) quad (a_(k+1) = idx(F, a)(a_k, θ_k))
  $

  #text(red)[TODO]

  #figure(
    image("ut/curvature_bias.svg", width: 75%),
    caption: [Bias en la dirección $theta$ .],
  ) <fig:curvature_bias>

  Incluyendo este término junto con $J_k pert(μ_k)$, obtenemos una mejor aproximación de la media,como apreciamos para toda la familia de distribuciones estudiada:


  #figure(
    image("ut/linear_step_curvature.svg", width: 75%),
    caption: [Bias en la dirección $theta$ .],
  ) <fig:linear_step_curvature>

  De igual forma que hemos entendido el término anterior, el término en $idx(S_k, θ θ)$ se puede entender como la proyección sobre el eje $θ$ del elipsoide asociado a $S_k$, y el término

  $
    (dt u''(θ_k))/2 idx(S_k, θ θ) mat(1; dt ω'(a_(k+1)))
  $

  se entiende igual que el anterior, si bien ahora afecta directamente a la coordenada $a$, e indirectamente a través a la coordenada $theta$.

  #figure(
    image("ut/linear_step_u_term.svg", width: 75%),
    caption: [Bias en la dirección $theta$ .],
  ) <fig:linear_step_u_term>


  Finalmente, podemos dibujar la aproximación de la media hasta segundo orden, que captura muy bien la no linealidad del mapa


  #figure(
    image("ut/linear_step_second_order.svg", width: 75%),
    caption: [Bias en la dirección $theta$ .],
  ) <fig:linear_step_second_order>



]


=== Covarianza

De igual forma, podemos calcular cada término de la matriz de covarianza. Las expresiones se desarrollan simbólicamente (ver `taylor_expansion.py`) para obtener

$
  pert(P_(k+1)) &= S_(k+1) - pert(μ_(k+1)) pert(μ_(k+1))^TT, \
  S_(k+1) &= \
  &= J_k S_k J_k^TT + J_k expec(pert(x_k) Q_k (pert(x_k))^TT) + expec(Q_k (pert(x_k)) pert(x_k)^TT) J_k^TT + expec(Q_k (pert(x_k)) Q_k (pert(x_k))^TT) + O(norm(pert(x_k))^4).
$

== Desarrollo de un método tipo unscented para este problema

Conocidas las expresiones exactas (hasta cierto orden) para la media y covarianza, podemos plantear el método UT para el mismo problema. Posteriormente, observaremos el fenómeno de realimentación de la covarianza, y desarrollaremos un método alternativo muy similar a la idea del "Modified Unscented Transform" propuesto en @julierNewMethodNonlinear2000 para evitar este fenómeno.

Dispondremos de 5 sigma-points, ${idx(X_k, 0), idx(X_k, 1), idx(X_k, 2), idx(X_k, 3), idx(X_k, 4)}$, con sus respectivos pesos $idx(W, i)$, construidos idénticamente al procedimiento descrito al principio del documento.

Asumamos que, para el instante $k$ los sigma-points tienen por media $hat(μ_k)$, y representan cierta covarianza $hat(P_k)$, ambas derivadas de la variable aleatoria $x_k + pert(x_k)$ con la que trabajamos en la sección anterior,

$
  hat(μ_k) = sum_i idx(W, i) idx(X_k, i) = x_k + expec(pert(x_k)) = x_k + pert(μ_k), \
  hat(P_k) = sum_i idx(W, i) (idx(X_k, i) - hat(μ_k)) (idx(X_k, i) - hat(μ_k))^TT = pert(P_k).
$

En el paso siguiente tendremos los sigma-points propagados $idx(Y_(k+1), i)$, y definimos

$
  sum_i idx(W, i) idx(Y_(k+1), i) = hat(μ_(k+1)), \
  sum_i idx(W, i) (idx(Y_(k+1), i) - hat(μ_(k+1))) (idx(Y_(k+1), i) - hat(μ_(k+1)))^TT = hat(P_(k+1)).
$

Definamos, para todo $k$,

$
  idx(d_k, i) = idx(Y_k, i) - idx(Y_k, 0),\
  c_k = sum_i idx(W, i) idx(d_k, i).
$

Para los sigma-points propagados, $idx(Y_(k+1), 0) = F(hat(μ_k))$, y definimos

$
  sum_i idx(W, i) idx(d_(k+1), i) idx(d_(k+1), i)^TT = hat(M_(k+1))
$

que se trata del momento de los sigma-points alrededor del central.

$
  hat(μ_(k+1)) = sum_i idx(W, i) idx(Y_(k+1), i) = idx(Y_(k+1), 0) + sum_i idx(W, i) idx(d_(k+1), i) = idx(Y_(k+1), 0) + c_(k+1),
$

lo que implica

$
  idx(Y_(k+1), i) - hat(μ_(k+1)) = idx(Y_(k+1), i) - idx(Y_(k+1), 0) - c_(k+1) = idx(d_(k+1), i) - c_(k+1),
$

y por lo tanto

$
  hat(P_(k+1)) = sum_i idx(W, i) (idx(d_(k+1), i) - c_(k+1)) (idx(d_(k+1), i) - c_(k+1))^TT = \
  = sum_i idx(W, i) (idx(d_(k+1), i) idx(d_(k+1), i)^TT - idx(d_(k+1), i) c_(k+1)^TT - c_(k+1) idx(d_(k+1), i)^TT + c_(k+1) c_(k+1)^TT) = \
  = hat(M_(k+1)) - (sum_i idx(W, i) idx(d_(k+1), i)) c_(k+1)^TT - c_(k+1) sum_i idx(W, i) idx(d_(k+1), i)^TT + c_(k+1) c_(k+1)^TT = \
  = hat(M_(k+1)) - c_(k+1) c_(k+1)^TT - c_(k+1) c_(k+1)^TT + c_(k+1) c_(k+1)^TT\
  = hat(M_(k+1)) - c_(k+1) c_(k+1)^TT.
$

Podemos apreciar que el método UT estima la covarianza usando los momentos brutos respecto al punto central, con una corrección de la media. Estudiemos esta corrección para entender el mecanismo por el que esto causa una degradación del método UT.

Para ello, definamos

$
  idx(η_k, i) = idx(X_k, i) - idx(X_k, 0) = idx(X_k, i) - hat(μ_k),
$

que por construcción satisface $sum_i idx(W, i) idx(η_k, i) = 0$ y $sum_i idx(W, i) idx(η_k, i) idx(η_k, i)^TT = hat(P_k)$.

Recordando la expansión de Taylor de la sección anterior, podemos escribir

$
  F(idx(X_k, 0) + idx(η_k, i)) - F(idx(X_k, 0)) = J_k idx(η_k, i) + Q_k (idx(η_k, i)) + O(norm(idx(η_k, i))^3),
$

evaluando todas las derivadas en el punto central $idx(X_k, 0)$. El lado de la izquierda es precisamente $idx(d_(k+1), i)$, luego

$
  c_(k+1) = sum_i idx(W, i) (J_k idx(η_k, i) + Q_k (idx(η_k, i)) + O(norm(idx(η_k, i))^3)).
$

Tras simplificar los términos lineales con $sum_i idx(W, i) idx(η_k, i) = 0$,

$
  c_(k+1) = sum_i idx(W, i) Q_k (idx(η_k, i)) + O(norm(η)^3).
$

que es el término no lineal en la actualización de la media de la sección anterior, pero calculados con una suma discreta. Por lo tanto $c_(k+1)$ es una aproximación numérica de la actualización no lineal exacta obtenida anteriormente.

Por el mismo argumento,

$
  hat(M_(k+1)) & = sum_i idx(W, i) idx(d_(k+1), i) idx(d_(k+1), i)^TT = \
  & = J_k hat(P_k) J_k^TT \
  & + J_k sum_i idx(W, i) idx(η_k, i) Q_k (idx(η_k, i))^TT \
  & + sum_i idx(W, i) Q_k (idx(η_k, i)) idx(η_k, i)^TT J_k^TT \
  & + sum_i idx(W, i) Q_k (idx(η_k, i)) Q_k (idx(η_k, i))^TT + O(norm(η_k)^4).
$

== Mecanismo de realimentación de la covarianza




= El método UT modificado (MUT)

En @julierNewMethodNonlinear2000 se propone una modificación al método, que justificaremos desde un ángulo diferente.

= Anexo 1 - Expresiones estadísticas

#theorem[Centro de gravedad esperado del mapa de una normal][
  Para una variable aleatoria $x ~ gauss(μ, P)$ en $ℝ^n$, y una función diferenciable $f: ℝ^n -> ℝ$ con requisitos de convergencia #box[$expec(|f(x)| norm(x)) < ∞$] y $expec(norm(∇ f(x))) < ∞$,

  $
    expec(x f(x)) = μ expec(f(x)) + P expec(∇ f(x))
  $
]<th:normal_center_of_grav>

#proof[
  Podemos encontrar $L$ tal que $P = L L^TT$ y que nos permita escribir #box[$x = μ + L w$] siendo $w ~ gauss(0, 1_(n × n))$.

  La PDF de la normal multivariable para $w$ es

  $
    φ(w) = e^(-1/2 w^TT w) / (2 π)^(n/2),
  $

  o escrito en cada una de las coordenadas

  $
    φ(w) = product_i e^(-1/2 w_i^2) / sqrt(2 π)
  $

  tenemos que cada coordenada de su gradiente es

  $
    pdv(φ(w), w_i) = -w_i φ(w)
  $

  Podemos calcular entonces para cada coordenada

  $
    expec(w_i f(w)) = ∫_(ℝ^n) f(w) w_i φ(w) dd(w),
  $

  separando la integral

  $
    expec(w_i f(w)) = ∫_(ℝ^(n-1)) (∫_ℝ f(w) w_i φ(w) dd(w_i)) dd(w_1) ... dd(w_(i-1)) dd(w_(i+1)) ....
  $

  La integral unidimensional interna se puede escribir por partes como

  $
    ∫_ℝ underbrace(f(w), u) underbrace(w_i φ(w) dd(w_i), dd(v)) = \
    = evaluated(-f(w) φ(w))_(w->-∞)^(w->∞) + ∫_ℝ φ(w) pdv(f, w_i) dd(w_i).
  $

  Sin entrar en más detalle, el primer término desaparece por los límites impuestos a $f$ en el teorema. Queda por tanto la expresión reducida a $expec(pdv(f, w_i))$, y sustituyendo de nuevo en la integral completa,

  $
    expec(w_i f(w)) = integral_ℝ^(n-1) expec(pdv(f, w_i)) dd(w_1) ... dd(w_(i-1)) dd(w_(i+1))... = expec(pdv(f, w_i))
  $

  por ser el valor esperado una constante.

  Definamos $g(w) = f(μ + L w) ≡ f(x)$, entonces, podemos escribir

  $
    expec(w_i g(w)) = expec(pdv(g, w_i)),
  $

  y a su vez

  $
    pdv(g, w_i) = sum_j pdv(f, x_j) pdv(x_j, w_i) = sum_j pdv(f, x_j) idx(L, j i),
  $

  luego

  $
    expec(w_i g(w)) = sum_j idx(L, j i) expec(pdv(f, x_j)) ≡ expec(w_i f(x)).
  $

  Con esto, podemos expandir

  $
    expec(x f(x)) = expec(μ f(x) + L w f(x)) = μ expec(f(x)) + L expec(w f(x)) = \
    = μ expec(f(x)) + L L^TT expec(∇ f(x)) = μ expec(f(x)) + P expec(∇ f(x))
  $

]

#theorem[Lema de Stein][
  Para una variable aleatoria $x ~ gauss(μ, P)$ en $ℝ^n$, y una función diferenciable $f: ℝ^n -> ℝ$ que cumpla $expec(|f(x)| norm(x)) < ∞$ y $expec(norm(∇ f(x))) < ∞$,

  $
    cov(x, f(x)) = expec((x - μ) f(x)) = P expec(∇ f(x)),
  $

  lo que permite obtener cada covarianza

  $
    cov(x_i, f(x)) = sum_j idx(P, i j) expec(pdv(f(x), x_j))
  $
]

#proof[

  $
    cov(x, f(x)) = expec((f(x) - expec(f(x)))(x - μ)) = \
    expec(x f(x) - μ f(x) - x expec(f(x)) + μ expec(f(x))) = \
    expec(x f(x)) - μ expec(f(x)) - μ expec(f(x)) + μ expec(f(x)) = \
    expec(x f(x)) - μ expec(f(x)).
  $

  Que da la expresión a demostrar con el @th:normal_center_of_grav.

]


