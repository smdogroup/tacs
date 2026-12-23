Shear, Moment and Torque Diagrams
=================================

.. automodule:: tacs.postprocess.vmt

Command-line usage
------------------

.. program-output:: python -m tacs.postprocess --help

API Reference
-------------

.. autofunction:: tacs.postprocess.computeVMTFromF5

.. autofunction:: tacs.postprocess.computeVMT

.. autofunction:: tacs.postprocess.deduceVMTAxis

.. autoclass:: tacs.postprocess.VMTResult
  :members:

.. autofunction:: tacs.postprocess.plotVMT

.. autofunction:: tacs.postprocess.scaleVMTResult

.. autofunction:: tacs.postprocess.writeVMTCsv

Several load cases and envelopes
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. autofunction:: tacs.postprocess.computeVMTCases

.. autofunction:: tacs.postprocess.computeEnvelope

.. autoclass:: tacs.postprocess.VMTEnvelope
  :members:

.. autofunction:: tacs.postprocess.plotVMTReport

.. autofunction:: tacs.postprocess.writeVMTEnvelopeCsv

Reading f5 files
^^^^^^^^^^^^^^^^

.. autofunction:: tacs.postprocess.loadF5

.. autoclass:: tacs.postprocess.F5Data
  :members:

.. autofunction:: tacs.postprocess.selectComponents

.. autofunction:: tacs.postprocess.listComponents
