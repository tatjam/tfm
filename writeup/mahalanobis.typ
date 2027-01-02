// Copyright (C) 2026 José Antonio Mayo García
// SPDX-License-Identifier: GPL-3.0-or-later

#import "utils.typ": *

En este apartado justificaremos la utilización del método NLL (Negative Log Likelihood) para comparar los pares media-covarianza obtenidos por cada método con la nube de puntos obtenida por Monte Carlo. Para ello, es conveniente primero introducir la distancia de Mahalanobis.

=== Distancia de Mahalanobis

La distancia de Mahalanobis o distancia estadística de un punto $x$ a una distribución $Q$ con cierta media $μ$ y matriz de covarianza $Σ$ se escribe @johnsonAppliedMultivariateStatistical2007[pág. 165]

$
  mahal(x, Q) = sqrt((x - μ)^TT Σ (x - μ)).
$

Para una variable aleatoria $X ~ gauss(μ, Σ)$, la distribución de $mahal(X, Q)^2$ es $chisquare_n$, una chi cuadrado con $n$ grados de libertad @johnsonAppliedMultivariateStatistical2007[pàg.  163], dónde $n$ es la cantidad de dimensiones del problema.

=== Distancia de Mahalanobis-Von Mises

Por otra parte, la aplicación de la distancia de Mahalanobis cuando una de las coordenadas es angular (es decir, las coordenadas MEE) no es apropiada, ya que las distancias podrían exceder $2π$ si consideramos los ángulos desenrollados.

Podríamos intentar solucionar este problema tomando todos los ángulos $mod 2π$. El problema es que entonces la distancia obtenida será sensible a la posición de la media en el cilíndro, como se aprecia en la siguiente figura.

#figure(
  image("img/statistics/naive_mahalanobis.png", width: 90%),
  caption: [Distancia de Mahalanobis, se aprecia que, al no tener en cuenta la geometría real del espacio, surge una discontinuidad que afecta gravemente a la evaluación de la distancia al punto naranja.],
) <fig:discontinuity>

Por otra parte, podríamos centrar nuestro sistema de coordenadas en la media angular de la distribución, y posteriormente realizar el enrollamiento $mod 2π$. De esta manera, alejamos la discontinuidad de la media.

#figure(
  image("img/statistics/wrapped_mahalanobis.png", width: 90%),
  caption: [Distancia de Mahalanobis alrededor de la media. Se reduce el efecto de la discontinuidad, siempre que la distribución esté suficientemente concentrada.],
) <fig:discontinuity2>

Por supuesto, si la distribución se vuelve suficientemente dispersa, el error cometido será significativo.

Para evitar estos problemas, consideremos
