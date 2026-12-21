.. _boundary-conditions:

Boundary conditions
###################

A boundary condition (BC) in runko is any problem-specific change to the fields
or the particles that the core algorithms do not know about.
The field solver, the particle pusher, the current depositer and the current filter
treat every cell and every particle alike.
A reflecting wall, a conducting edge or a driving antenna does not:
each acts on a region, on a subset of particles, or at a given moment in the lap.

Runko keeps the BCs out of the core.
Each BC lives in its own pair of files in ``src/runko/bcs/``,
a folder that holds only BCs, and nothing in ``src/runko/emf/`` or ``src/runko/pic/`` includes them.
Like ``io/`` and ``comm/``, the folder is connected to the actions in ``actions/sim_env.c++``,
so writing a new BC requires no change to the action machinery.
The BCs that come with runko double as templates for new ones:

* ``edge.{h,c++}``: ``edge_region`` sets E, B or J to fixed values on one side of a plane
  (field constraint),
* ``reflector.{h,c++}``: ``reflector_wall`` reflects particles at a wall that may move
  (particle BC),
* ``antenna.{h,c++}``: ``antenna_mode`` adds an external current that evolves in time
  (current source).

The common machinery (the list of BC types, registration and dispatch)
is in ``bcs.{h,c++}``.


Using boundary conditions
=========================

The Python module ``runko.bcs`` holds one class per BC.
An instance holds the parameters of one wall, one edge or one antenna mode.
Register the instances on every tile before configuring the simulation:

.. code:: python

   wall = runko.bcs.reflector_wall(walloc=15.0)
   edge = runko.bcs.edge_region(direction=0, side=0, position=15.0,
                                E_components=0b110, B_components=0, J_components=0b110)

   for idx in tile_grid.local_tile_indices():
       tile = runko.pic.threeD.Tile(idx, conf)
       tile.register_bc(wall)
       tile.register_bc(edge)
       tile_grid.add_tile(tile, idx)

BCs belong to the simulation, not to a tile:
the simulation stores them as context variables (see :doc:`ecs`).
``configure_simulation`` collects them from the tiles
and throws if two tiles registered different instances of the same BC type.

The lap function then decides where the BCs act.
``apply_bcs(mode)`` applies every registered BC to the quantity that ``mode`` names,
``add_bcs_j()`` adds the current of the BCs that are sources,
and ``advance_bcs()`` moves every BC to the next lap.
An excerpt of the shock lap (``projects/pic-shock/pic.py``):

.. code:: python

   x.grid_push_half_b()
   x.grid_apply_bcs(comm_mode.emf_B)
   ...
   x.prtcl_push()
   x.prtcl_deposit_current()
   x.grid_apply_bcs(comm_mode.pic_particle)
   x.comm_external(comm_mode.pic_particle)
   ...
   x.grid_push_e()
   x.grid_apply_bcs(comm_mode.emf_E)
   ...
   x.grid_advance_bcs()

and of the driven turbulence lap (``projects/pic-turbulence/pic.py``):

.. code:: python

   x.grid_push_e()
   x.grid_add_bcs_j()
   x.grid_add_current()

The calls are no-ops when no BC acts on that quantity,
so the same lap works with or without BCs.


Hooks
=====

A BC is a C++ struct listed in ``runko::bc_types``.
Its data members are its parameters.
Its behavior comes from optional static member functions, the *hooks*.
Each hook receives the simulation and all registered instances of the BC:

.. list-table::
   :header-rows: 1

   * - Hook
     - Called by
     - Place in the lap
     - Used by
   * - ``update_b(sim, std::span<const BC>)``
     - ``apply_bcs(emf_B)``
     - after ``push_half_b``
     - ``edge_region``
   * - ``update_e(sim, std::span<const BC>)``
     - ``apply_bcs(emf_E)``
     - after ``push_e`` or ``add_current``
     - ``edge_region``
   * - ``update_j(sim, std::span<const BC>)``
     - ``apply_bcs(emf_J)``
     - after the current is exchanged and/or filtered
     - ``edge_region``
   * - ``add_j(sim, std::span<const BC>)``
     - ``add_bcs_j()``
     - once, before ``add_current``
     - ``antenna_mode``
   * - ``update_prtcls(sim, std::span<const BC>)``
     - ``apply_bcs(pic_particle)``
     - after ``deposit_current``, before particle and current communication
     - ``reflector_wall``
   * - ``advance(sim, std::span<BC>)``
     - ``advance_bcs()``
     - once, at the end of the lap
     - ``reflector_wall``, ``antenna_mode``

``apply_bcs`` skips the hooks that a BC does not declare;
the check happens at compile time with ``if constexpr (requires ...)``.
The hooks apply the BC at the current lap and do not change the BC itself;
only ``advance`` does, for example to move a wall by ``betawall * cfl``.
The ``update_*`` hooks set values, so a lap may call them more than once:
the shock lap constrains J both before and after filtering.
``add_j`` adds to J and therefore has its own action, which the lap calls exactly once.
Hooks act on the local tiles.
The ``comm_local`` and ``comm_external`` calls that follow them in the lap
copy the result into the halos.

The BC types are called in the order of ``bc_types``,
and the instances of one type in registration order.


Particle BCs and charge conservation
====================================

``update_prtcls`` runs after ``deposit_current``,
so J already holds the straight path of every particle through the last push.
A particle BC that moves or removes particles corrects J itself,
directly in the lattice and before J is communicated, so that no extra field is needed.
``reflector_wall::update_prtcls`` shows the procedure:
for every particle behind the wall it cancels the deposited path,
and for a reflected particle it deposits the true path to the wall and back.
Its ``zigzag_1st_deposit_atomic`` deposits the current of one straight path segment.
That function is a copy of the per-particle body of the atomic zigzag depositer
(``pic/particle_current_zigzag_1st.c++``), kept identical to it,
so that a new particle BC needs no changes to the core.


Adding a boundary condition
===========================

1. Copy the BC that is closest to the new one,
   for example ``edge.{h,c++}`` to ``<name>.{h,c++}``.
   Declare the struct, its parameters, ``operator==`` and the hooks it needs.
2. Implement the hooks and ``static void bind(pybind11::module&)``,
   which defines the Python class of the struct in ``runko.bcs`` (for example ``runko.bcs.edge_region``).
3. Add ``<name>.c++`` to ``BC_FILES`` in ``src/CMakeLists.txt``.
4. Include ``<name>.h`` in ``bcs.h`` and add the struct to ``bc_types``.

Registration, application, Python parsing, the consistency check in ``configure_simulation``
and the Python module all iterate over ``bc_types``,
so step 4 connects the new BC to all of them.
A minimal header:

.. code:: c++

   struct my_bc {
     float x0 = 0;  // parameters

     [[nodiscard]] constexpr bool operator==(const my_bc&) const = default;

     static void update_e(runko::simulation_context&, std::span<const my_bc>);
     static void bind(pybind11::module&);
   };

Keep the struct trivially copyable when a kernel captures it by value, as ``edge_region`` does.
Keep the state of the BC in its data members,
so that ``advance`` is the only place where the state changes.
Put scratch data, such as the buffers of ``antenna_mode``, in a context variable
that is private to the ``.c++`` file.


Caveats
=======

* ``add_bcs_j`` adds the antenna current unfiltered;
  call it after the last filter pass, and before ``apply_bcs(emf_J)`` if a constraint should act on it.
* The corrections of a particle BC assume the ``zigzag_1st`` depositer.
* An ``edge_region`` covers the cell at ``position``, whose normal E and J components
  lie half a cell beyond it. A conductor at a reflecting wall therefore sets only the
  tangential components (``E_components=0b110, J_components=0b110``);
  zeroing ``Jx`` there would remove plasma current and break charge conservation.
* ``advance`` runs for every BC type at once.
  A lap that calls ``advance_bcs`` moves the walls and steps the antenna together.
* The conducting ``edge_region`` that the shock places at the wall does not move with a moving wall.
