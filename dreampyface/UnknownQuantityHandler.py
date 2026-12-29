# Provides access to the UnknownQuantityHandler in the C++ code.


from . import libdreampy


class UnknownQuantityHandler:
    

    def __init__(self, ptr):
        """
        Constructor.

        :param ptr: Pointer to the C++ Simulation object to use for access to the UnknownQuantityHandler.
        """
        self.ptr = ptr


    def getData(self, name):
        """
        Returns the solution for the named unknown quantity at the saved
        time steps (see ``getCurrentData()`` for the most recent solution,
        which may not have been saved).
        The method returns a dict with the following keys:
          
          'p':  Momentum grid (if applicable)
          'xi': Pitch grid (if applicable)
          'r':  Radial grid (if applicable)
          't':  Time grid
          'x':  Unknown data
        """
        return libdreampy.get_unknown_data(self.ptr, name)[name]


    def getCurrentData(self, name):
        """
        Returns the most recent solution for the named unknown quantity,
        also if it has not been saved: e.g. in a terminate function, the
        solution which the function is evaluated for, and in a time step
        callback, the solution of the step just taken. The method returns
        a dict with the same keys as ``getData()``, apart from 't', with
        the data of a single time point in 'x'.
        """
        d = libdreampy.get_unknown_current_data(self.ptr, name)[name]
        # (The data has no time of its own)
        d.pop('t', None)
        return d


    def getInfo(self, name=None):
        """
        Returns information about one or all unknown quantities in
        the simulation. Each entry contains the following fields:

          description: Description of unknown quantity.
          equation:    Description of which equation is used to evolve the quantity.
          nelements:   Total number of elements used for unknown quantity.
          nmultiples:  Number of "multiples" represented by the unknown quantity (e.g. number of ion species and charge states).

        :param name: Name of unknown quantity to return info for. If ``None``, return info for all quantities.
        """
        if name is None:
            return libdreampy.get_unknowns(self.ptr)
        else:
            return libdreampy.get_unknown_info(self.ptr, name)

