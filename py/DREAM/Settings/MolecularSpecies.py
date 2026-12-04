# Species of the molecular reactions, identified by their nuclear composition.
#
# A species is a collection of nuclides, and a nuclide is identified by its
# proton number Z and mass number A. Two species are equal if they consist of
# the same nuclides, so the name of an ion species never matters when matching
# it to the reactions in MolecularReactionData.py.
#
# Example:
#
#   NUCLIDE_D = Nuclide(Z=1, A=2, mass=3.3435837724e-27, symbol="D")
#   D2 = Species({NUCLIDE_D: 2})


class Nuclide:
    """
    A nuclide, identified by (Z, A). The mass [kg] and symbol are only
    used for computing masses and printing, never for comparing.
    """
    def __init__(self, Z, A, mass=0.0, symbol=""):
        self.Z = Z
        self.A = A
        self.mass = mass
        self.symbol = symbol


    # Nuclides are equal if they have the same Z and A
    # (__hash__ lets nuclides be used as dictionary keys).
    def __eq__(self, other):
        return isinstance(other, Nuclide) and self.Z == other.Z and self.A == other.A


    def __hash__(self):
        return hash((self.Z, self.A))


class Species:
    """
    A molecular or atomic species, given as a dict {Nuclide: count},
    e.g. {NUCLIDE_D: 2} for D2.
    """
    def __init__(self, nuclides):
        self.nuclides = nuclides
        self.Z = 0          # Summed nuclear charges
        self.mass = 0.0     # Summed mass of the nuclides [kg]
        self.nuclei = 0     # Number of nuclei (1 for atoms)
        for nuclide, count in nuclides.items():
            self.Z += nuclide.Z * count
            self.mass += nuclide.mass * count
            self.nuclei += count


    # Species are equal if they consist of the same nuclides
    # (__hash__ lets species be used as dictionary keys).
    def __eq__(self, other):
        return isinstance(other, Species) and self.nuclides == other.nuclides


    def __hash__(self):
        return hash(tuple(sorted((nuclide.Z, nuclide.A, count) for nuclide, count in self.nuclides.items())))


    def __str__(self):
        """
        Chemical formula, heaviest element first (e.g. "ArD", "D2"). Only used
        for printing, never for comparing species.
        """
        s = ""
        for nuclide in sorted(self.nuclides, key=lambda nuclide: (-nuclide.Z, nuclide.A)):
            s += nuclide.symbol
            if self.nuclides[nuclide] > 1:
                s += str(self.nuclides[nuclide])
        return s


class Lepton:
    """
    Electrons in the reactions. They are not ion species, and they only
    compare equal to themselves.
    """
    def __init__(self, symbol):
        self.symbol = symbol


    def __str__(self):
        return self.symbol


ELECTRON = Lepton("e")
RUNAWAY  = Lepton("RE")
