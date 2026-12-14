# Object for handling the ion density 'n_i'

import matplotlib.pyplot as plt
import numpy as np
import re

from .IonSpecies import IonSpecies
from .OutputException import OutputException
from .UnknownQuantity import UnknownQuantity
from ..Settings import MolecularReactionData as reaction_data
from ..Settings.MolecularSpecies import ELECTRON, RUNAWAY


class IonHandler(UnknownQuantity):

    
    def __init__(self, name, data, grid, output, attr=list()):
        """
        Constructor.
        """
        super(IonHandler, self).__init__(name=name, data=data, attr=attr, grid=grid, output=output)

        self.data = data
        self.meta = output.ionmeta
        self.ions = list()

        # Verify that data is consistent
        nZ0 = sum([Z+1 for Z in self.meta.Z])
        if nZ0 != data.shape[1]:
            raise OutputException("Inconsistent size of data array. Expected nZ0 = {}, but it was {}."
                .format(nZ0, data.shape[1]))

        # Add ions
        iidx = 0
        for name, Z in zip(self.meta.names, self.meta.Z):
            self.addIon(name=name, Z=Z, data=data[:,iidx:(iidx+Z+1),:], attr=attr)
            iidx += Z+1


    def __contains__(self, name):
        """
        Check if this list of ions contains an ion with the given name.
        """
        for ion in self.ions:
            if ion.getName() == name:
                return True

        return False


    def __getitem__(self, i):
        """
        If i is a string, retrieves an 'IonSpecies' object by name.
        Otherwise, if i is an integer, returns the ion by index.

        If also Z0 is specified (and is an integer), returns an
        'IonState' object corresponding to the selected charge state.
        """
        idx, Z0 = None, None

        ion = None
        if type(i) == str:
            ion = self.getIonByName(i)
        else:
            if type(i) == tuple or type(i) == list:
                idx = i[0]
                Z0 = i[1]
            else:
                idx = i

            ion = self.ions[idx]

        if Z0 is not None:
            return ion[Z0]
        else:
            return ion


    def __repr__(self):
        """
        Convert this IonHandler to an "official" string representation.
        """
        return self.__str__()


    def __str__(self):
        """
        Convert this IonHandler object to a string.
        """
        # TODO also show relative abundance
        s = "{} ion species\n".format(len(self.ions))
        for ion in self.ions:
            s += "   {:2s} (Z = {:3d})  {:.3e} particles\n".format(ion.getName(), ion.getCharge(), ion.getParticleNumber())
        
        return s


    def addIon(self, name, Z, data, attr=list()):
        """
        Adds a new ion to the list of ions.
        """
        self.ions.append(IonSpecies(name=name, Z=Z, data=data, grid=self.grid, output=self.output, attr=attr))
    
    
    def getIonByName(self, name):
        """
        Returns the ion with the specified name.
        """
        for ion in self.ions:
            if ion.getName() == name:
                return ion

        raise KeyError("No ion named '{}' found in the output.".format(name))


    def getIonOffset(self, name, Z0=0):
        """
        Returns the array index of the named ion species (and charge state)
        which can be used to index a vector with all ion species located one
        after another.
        """
        return self.meta.getIonOffset(name=name, Z0=Z0)


    def ionNameToIndex(self, name):
        """
        Returns the index of the named ion species.
        """
        for i in range(len(self.ions)):
            if self.ions[i].getName() == name:
                return i

        raise KeyError("No ion named '{}' found in the output.".format(name))


    def getMultiples(self):
        """
        Get the number of "multiples" (e.g. number of ion species and
        charge states) covered by this quantity. The total number of elements
        in 'self.data' is the size of the grid on which this quantity lives
        (i.e. scalar grid, fluid grid, or a kinetic grid) times this number.
        """
        n = 0
        for ion in self.ions:
            n += ion.Z+1

        return n


    def plot(self, t=-1, ax=None, show=None, **kwargs):
        """
        Visualize the ion charge state densities.
        """
        self.histogram(t=t, ax=ax, show=show, **kwargs)


    def histogram(self, t=-1, ax=None, show=None, **kwargs):
        """
        Create a histogram of the ion charge state densities.
        """
        genax = ax is None

        if genax:
            ax = plt.axes()

            if show is None:
                show = True

        x = [0]
        y = [0]
        labels = ['']
        for i in range(len(self.ions)):
            ion = self.ions[i]
            for state in ion.ionstates:
                x.append(x[-1]+1)
                y.append(state.integral(t=t))
                labels.append(state.getRomanName())
        
        x = x[1:]
        y = y[1:]
        labels = labels[1:]

        #ax.hist(y, weights=x)
        ax.bar(x, y, tick_label=labels, **kwargs)
        lbls = ax.get_xticklabels()
        plt.setp(lbls, rotation=45)

        if show:
            plt.show(block=False)

        return ax


    def plotRates(self, r=None, ax=None, show=None, log=False, decades=15, important=None, reactant=None, product=None, **kwargs):
        """
        Plot the rate of each enabled molecular reaction vs time.

        :param r:         Radial grid index (0, 1, ...). If None, plot the volume average over radius.
        :param log:       If True, use a logarithmic y-axis.
        :param decades:   With log=True, number of decades shown below the largest rate.
        :param important: If given, only plot this number of reactions with the largest maximum rate during the simulation.
        :param reactant:  If given, only plot reactions with this ion species (name as in the simulation) as a reactant.
        :param product:   If given, only plot reactions with this ion species (name as in the simulation) as a product.
        """
        genax = ax is None
        if genax:
            ax = plt.axes()
            if show is None:
                show = True

        R = self.output.other.fluid['molecularReactionRates'].data[:]   # (nt, nReactions, nr)
        if R.ndim == 2:
            R = R[:, None, :]
        names = self.output.settings.eqsys.n_i.enabled_reaction_names
        t = self.grid.t[1:]
        reactions = {reaction["name"]: reaction for reaction in reaction_data.MOLECULAR_REACTIONS}

        # Species of the ion species given as 'reactant' and 'product'
        wanted = {}
        for side, name in (("reactants", reactant), ("products", product)):
            if name is None:
                continue

            species = None
            for ion in self.output.settings.eqsys.n_i.ions:
                if ion.name == name:
                    species = ion.species
            if species is None:
                raise OutputException(f"plotRates: No ion species named '{name}' takes part in the molecular reactions.")
            wanted[side] = species

        # Rate of each selected reaction vs time
        rates = []
        for k, name in enumerate(names):
            selected = True
            for side, species in wanted.items():
                found = False
                for s, Z0, coefficient in reactions[name][side]:
                    if s == species:
                        found = True
                if not found:
                    selected = False

            if not selected:
                continue

            if r is None:
                y = self.grid.integrate(R[:, k, :]) / self.grid.integrate(np.ones(R.shape[2]))
            else:
                y = R[:, k, r]
            rates.append((name, y))

        # Keep the reactions with the largest maximum rate
        if important is not None:
            rates.sort(key=lambda rate: np.max(rate[1]), reverse=True)
            rates = rates[:important]

        # One distinct colour per reaction (the default cycle repeats after 10)
        colors = plt.cm.turbo(np.linspace(0, 1, max(len(rates), 1)))

        ymax = 0
        for k, (name, y) in enumerate(rates):
            # Legend: the reaction in mathtext, e.g. e⁻ + D₂ → 2 e⁻ + D₂⁺
            sides = []
            for side in ("reactants", "products"):
                terms = []
                for species, Z0, coefficient in reactions[name][side]:
                    if species is ELECTRON:
                        term = r"\mathrm{e}^{-}"
                    elif species is RUNAWAY:
                        term = r"\mathrm{e}^{-}_{\mathrm{RE}}"
                    else:
                        # Formula with the number of atoms as subscripts, e.g. D_2
                        term = re.sub(r"([A-Za-z]+)(\d+)", r"\\mathrm{\1}_{\2}", str(species))
                        if term == str(species):
                            term = r"\mathrm{" + term + "}"
                        if Z0 == 1:
                            term += "^{+}"
                        elif Z0 > 1:
                            term += "^{" + str(Z0) + "+}"
                    if coefficient > 1:
                        term = str(coefficient) + r"\," + term
                    terms.append(term)
                sides.append(" + ".join(terms))
            label = "$" + r" \rightarrow ".join(sides) + "$"

            ax.plot(t, y, label=label, color=colors[k], **kwargs)
            ymax = max(ymax, np.max(y))

        ax.set_xlabel(r'Time $t$ (s)')
        ax.set_ylabel(r'Reaction rate (m$^{-3}$ s$^{-1}$)')
        if log:
            ax.set_yscale('log')
            # Rates far below the largest one would otherwise squash the plot
            if ymax > 0:
                ax.set_ylim(bottom=ymax * 10**(-decades), top=ymax * 10)
        ax.legend()

        if show:
            plt.show(block=False)

        return ax
