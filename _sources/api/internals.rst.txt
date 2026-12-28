Internals
=========

These modules do the actual work behind :class:`~geeneus.Proteome.ProteinManager`. :doc:`../guide/how_it_works` explains how they fit together.

.. warning::

   None of this is a stable interface. It's documented for people working on geeneus, and may change in any release.


Accessions
----------

.. automodule:: geeneus.backend.Accessions
   :members:


Networking
----------

.. automodule:: geeneus.backend.Networking
   :members:
   :show-inheritance:


Request parser
--------------

.. automodule:: geeneus.backend.ProteinParser
   :members:


Protein records
---------------

.. automodule:: geeneus.backend.ProteinObject
   :members:


UniProt and InterPro
--------------------

.. automodule:: geeneus.backend.UniprotAPI
   :members:


Isoforms
--------

.. automodule:: geeneus.backend.Isoforms
   :members:
   :show-inheritance:
