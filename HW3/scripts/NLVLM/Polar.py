from math import *
from functools import lru_cache
from scipy.interpolate import interp1d

def readAeroData(filename):

    aoa = []
    cl = []
    cd = []
    test = []
    try:
        with open(filename, 'r') as f:
            # 1. Skip the first line (the header)
            next(f)

            # 2. Iterate over the remaining lines
            for line in f:
                # Strip leading/trailing whitespace and split the line by space or tab
                parts = line.strip().split()

                # Ensure the line is not empty and has exactly 4 columns of data
                if len(parts) == 4:
                    try:
                        aoa.append(float(parts[0]))
                        cl.append(float(parts[1]))
                        cd.append(float(parts[2]))
                        test.append(float(parts[3]))
                    except ValueError:
                        print(f"Skipping line due to non-numeric data: {line.strip()}")
                elif line.strip(): # Check if line is not just empty whitespace
                     print(f"Skipping malformed line (expected 4 columns): {line.strip()}")


    except FileNotFoundError:
        print(f"Error: The file '{filename}' was not found.")
        return [], [], [], []
    except Exception as e:
        print(f"An unexpected error occurred: {e}")
        return [], [], [], []

    return aoa, cl, cd, test

# The polar is read and the splines are built only once (previously the file
# was re-read at every call, i.e. nj times per non-linear iteration).
@lru_cache(maxsize=None)
def _splines(filename):
    aoa, cl, cd, test = readAeroData(filename)
    return (interp1d(aoa, cl, fill_value = "extrapolate", kind = 'quadratic'),
            interp1d(aoa, cd, fill_value = "extrapolate", kind = 'quadratic'),
            interp1d(aoa, test, fill_value = "extrapolate", kind = 'linear'),
            min(aoa), max(aoa))

_polarFile = "SC20412_cruise.dat"

def setPolarFile(filename):
    # Select the sectional polar used by ClPolar, CdPolar, getTestCriterion
    global _polarFile
    _polarFile = filename

@lru_cache(maxsize=None)
def flagOnset(filename=None):
    # Onset AoA [deg] of stall/buffet: first tabulated AoA whose flag is > 0.
    # The flag is treated as a step (no interpolation): AoA >= onset is invalid.
    # Returns +inf if the polar never flags.
    aoa, cl, cd, test = readAeroData(filename or _polarFile)
    for a, t in zip(aoa, test):
        if t > 0.0:
            return a
    return float("inf")

def getMargin(alpha):
    # Margin to stall/buffet onset [deg]; must be > 0 for a valid section
    return flagOnset(_polarFile) - alpha

def polarRange():
    # AoA range [deg] covered by Polar.dat (outside: extrapolation)
    s = _splines(_polarFile)
    return s[3], s[4]

def ClPolar(alpha):
    return _splines(_polarFile)[0](alpha)

def CdPolar(alpha):
    return _splines(_polarFile)[1](alpha)

# Use this to pass the information about an invalid condition (stall or buffet).
# True if the section is at or beyond onset (step at the first flagged row of the polar).
def getTestCriterion(alpha):
    return alpha >= flagOnset(_polarFile)
