-- This reservoir simulation deck is made available under the Open Database
-- License: http://opendatacommons.org/licenses/odbl/1.0/. Any rights in
-- individual contents of the database are licensed under the Database Contents
-- License: http://opendatacommons.org/licenses/dbcl/1.0/

-- Copyright (C) 2026, NORCE Research AS

CNAMES
 C1 CO2 H2O /

TCRIT
 190.56 304.13 647.1 /
PCRIT
 45.99 73.77 220.64 /
VCRIT
 0.0986 0.0940 0.0559 /
MW
 16.043 44.010 18.015 /
ACF
 0.0115 0.2236 0.3449 /
-- Vapour-phase interaction coefficients; those with H2O after Soreide and
-- Whitson (1992).
BIC
 0.1
 0.4850 0.1896 /

SALINITY
 1.0 /

ROCK
 100 0 /

WSF
-- Sw   krw
   0.2  0.0
   0.6  0.3
   1.0  1.0 /

GSF
-- Sg   krg   Pcgw
   0.0  0.0   0.0
   0.4  0.3   0.0
   0.8  1.0   0.0 /

STCOND
 15.0 1.0 /

RTEMP
 60 /
