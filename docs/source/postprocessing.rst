.. _PostProcessing:

PostProcessing
==============

.. automodule:: xpsi.PostProcessing

For sky maps and movies of a run's best-fit (or any) parameter vector, see
:func:`~xpsi.PhotospherePlotter.image_best_fit`.

.. autosummary::

    xpsi.PostProcessing.Runs
    xpsi.PostProcessing.CornerPlotter
    xpsi.PostProcessing.SignalPlotter
    xpsi.PostProcessing.ResidualPlot
    xpsi.PostProcessing.Residual1DPlot
    xpsi.PostProcessing.ResidualStructurePlot
    xpsi.PostProcessing.PulsePlot
    xpsi.PostProcessing.SpectrumPlot

.. autoclass:: xpsi.PostProcessing.Runs
    :members:
    :show-inheritance:

.. autoclass:: xpsi.PostProcessing.CornerPlotter
    :members:
    :show-inheritance:

.. autoclass:: xpsi.PostProcessing.SignalPlotter
    :members:
    :show-inheritance:

.. autoclass:: xpsi.PostProcessing.ResidualPlot
    :members:
    :show-inheritance:

.. autoclass:: xpsi.PostProcessing.Residual1DPlot
    :members:
    :show-inheritance:

.. autoclass:: xpsi.PostProcessing.ResidualStructurePlot
    :members:
    :show-inheritance:

.. autoclass:: xpsi.PostProcessing.PulsePlot
    :members:
    :show-inheritance:

.. autoclass:: xpsi.PostProcessing.SpectrumPlot
    :members:
    :show-inheritance:

Base classes for development
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. autosummary::

    xpsi.PostProcessing._signalplot.SignalPlot
    xpsi.PostProcessing._postprocessor.PostProcessor
    xpsi.PostProcessing._backends.NestedBackend
    xpsi.PostProcessing._run.Run
    xpsi.PostProcessing._metadata.Metadata

.. autoclass:: xpsi.PostProcessing._signalplot.SignalPlot
    :members:

.. autoclass:: xpsi.PostProcessing._postprocessor.PostProcessor
    :members:

.. autoclass:: xpsi.PostProcessing._backends.NestedBackend
    :members:
    :show-inheritance:

.. autoclass:: xpsi.PostProcessing._run.Run
    :members:
    :show-inheritance:

.. autoclass:: xpsi.PostProcessing._metadata.Metadata
    :members:
