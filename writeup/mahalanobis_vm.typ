// Copyright (C) 2026 José Antonio Mayo García
// SPDX-License-Identifier: GPL-3.0-or-later

#import "utils.typ": *

Por otra parte, la aplicación de la distancia de Mahalanobis cuando una de las coordenadas es angular (es decir, las coordenadas MEE) no es apropiada, ya que las distancias podrían exceder $2π$ si consideramos los ángulos desenrollados.

Podríamos intentar solucionar este problema tomando todos los ángulos $mod 2π$. El problema es que entonces la métrica será sensible a la posición de la media en el cilíndro, como se aprecia en la siguiente figura.

#figure(
  image("img/statistics/naive_mahalanobis.png", width: 90%),
  caption: [Distancia de Mahalanobis, se aprecia que, al no tener en cuenta la geometría real del espacio, surge una discontinuidad que afecta gravemente a la evaluación de la distancia al punto naranja.],
) <fig:discontinuity>

Por otra parte, podríamos centrar nuestro sistema de coordenadas en la media angular de la distribución, y posteriormente realizar el enrollamiento $mod 2π$.

#figure(
  image("img/statistics/wrapped_mahalanobis.png", width: 90%),
  caption: [Distancia de Mahalanobis alrededor de la media. Se reduce el efecto de la discontinuidad, siempre que la distribución esté suficientemente concentrada.],
) <fig:discontinuity2>

