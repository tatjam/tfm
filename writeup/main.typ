// Copyright (C) 2026 José Antonio Mayo García
// SPDX-License-Identifier: GPL-3.0-or-later

#import "@preview/ilm:1.4.2": *
#import "utils.typ": *
#import "@preview/ctheorems:1.1.3": *

#show: thmrules

#show: frame-style(kind: "example", styles.thmbox)
#show: frame-style(kind: "note", styles.thmbox)

#set text(lang: "es")
#set text(font: "Noto Sans")
#show math.equation: set text(font: "Fira Math", fallback: true)
#set quote(block: true)

#show figure: set block(breakable: true)

#show: ilm.with(
  title: [TFM (CAMBIAR PORTADA)],
  author: "José Antonio Mayo García",
  bibliography: bibliography("refs.bib"),
  figure-index: (enabled: true),
  table-index: (enabled: false),
  listing-index: (enabled: false),
)

= Introducción

== Conciencia Situacional Espacial (SSA) y el realismo de la incertidumbre

#include "ssa.typ"

== Elementos orbitales e incertidumbre angular

#include "elements.typ"

== Objectivos y alcanze del trabajo

#include "objectives.typ"

= Modelo orbital y representación de estado

== Problema de Kepler

#include "kepler.typ"

== Perturbaciones gravitacionales

#include "gravity_perturb.typ"

== Perturbación del rozamiento

#include "drag_perturb.typ"

== Elementos equinoctiales modificados

#include "mee.typ"

= Métodos de propagación de incertidumbre

== Monte Carlo (MC)

#include "mc.typ"

== Matriz de Transición de Estados (STM)

#include "stm.typ"

== Transformada Unscented (UT)

#include "ut.typ"

== Gauss Von Mises (GVM)

#include "gvm.typ"

= Metodología de validación

== Casos de estudio

#include "cases.typ"

== Distribución de partida en MEE

#include "mee_dist.typ"

== Comparación euclídea por distancia de Mahalanobis

#include "mahalanobis.typ"

== Comparación por distancia de Mahalanobis-Von Mises

#include "mahalanobis_vm.typ"

== Comparación euclídea por distancia de Wasserstein

#include "wasserstein.typ"

= Resultados

= Conclusiones y trabajo futuro
