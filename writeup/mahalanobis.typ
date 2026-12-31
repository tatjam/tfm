// Copyright (C) 2026 José Antonio Mayo García
// SPDX-License-Identifier: GPL-3.0-or-later

#import "utils.typ": *

La distancia de Mahalanobis o distancia estadística de un punto $x$ a una distribución $Q$ con cierta media $μ$ y matriz de covarianza $Σ$ se escribe @johnsonAppliedMultivariateStatistical2007

$
  mahal(x, Q) = sqrt((x - μ)^TT Σ (x - μ)).
$

Esta distancia nos permite construir un método para comparar una nube de puntos contra varias distribuciones en lo relativo a su media y covarianza.

