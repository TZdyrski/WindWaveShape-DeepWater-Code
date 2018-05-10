#!/home/tzdyrski/bin/maple -q
#
# Unit tests for MultipleScales.mpl.
#
# Written for Maple 2017
# Thomas Zdyrski (tzdyrski@ucsd.edu)
# 19 March 2018

# Clear environment
restart:

# Load packages
read("MultipleScales.mpl"):
read("LinDamped.mpl"):
read("VanDerPol.mpl"):
read("Duffing.mpl"):
read("StokesWaves.mpl"):
read("Graphene.mpl"):

interface(ansi=true, errorbreak=2):

# Test MultipleScales
MultipleScales:-UnitTests():

# Test LinDamped
LinDamped:-UnitTests():

# Test VanDerPol
VanDerPol:-UnitTests():

# Test Duffing
Duffing:-UnitTests():

# Test StokesWaves
StokesWaves:-UnitTests():

# Test Graphene
Graphene:-UnitTests();

