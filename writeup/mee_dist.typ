// Copyright (C) 2026 José Antonio Mayo García
// SPDX-License-Identifier: GPL-3.0-or-later

#import "utils.typ": *

Uno de los primeros problemas que surgen al estudiar la incertidumbre en coordenadas MEE es que la incertidumbre sobre la posición del objeto, generalmente, se da como una Gaussiana en coordenadas euclídeas. Por lo tanto, esta misma incertidumbre no es gaussiana en coordenadas MEE, y deberemos realizar algún tipo de transformación.

Los métodos basados en distribuciones gaussianas necesitan una media y matriz de covarianza de partida. Una opción bastante razonable, especialmente para evitar introducir errores en los momentos de partida que distorsionen la evaluación, es realizar un muestreo Monte Carlo suficientemente grande y obtener los momentos numéricos. Para nuestro caso, utilizaremos $N=10^7$ con semilla de muestreo fija para cada caso.

Por otra parte, el método GVM parte de una distribución Gauss-Von Mises. En este caso, procederemos a partir de los momentos previamente calculados, y obtendremos por ajuste de momentos la Gauss-Von Mises más cercana.

Las medias, matrices de covarianzas y parámetros GVM obtenidos están disponibles en el fichero adjunto al PDF `cases.json` para cada caso.

