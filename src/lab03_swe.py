import numpy as np
from PyMPDATA import (
    Options,
    ScalarField,
    Solver,
    Stepper,
    VectorField,
    boundary_conditions,
)


class ShallowWaterEquationsIntegratorWithBathymetry:
    def __init__(
        self, *, h_initial: np.ndarray, bathymetry: np.ndarray, options: Options = None
    ):
        options = options or Options(nonoscillatory=True, infinite_gauge=True)
        self.bathymetry = bathymetry
        X, Y, grid = 0, 1, h_initial.shape
        stepper = Stepper(options=options, grid=grid)
        kwargs = {
            "boundary_conditions": [boundary_conditions.Periodic()] * len(grid),
            "halo": options.n_halo,
        }
        advectees = {
            "h": ScalarField(h_initial, **kwargs),
            "uh": ScalarField(np.zeros(grid), **kwargs),
            "vh": ScalarField(np.zeros(grid), **kwargs),
        }
        self.advector = VectorField(
            (np.zeros((grid[X] + 1, grid[Y])), np.zeros((grid[X], grid[Y] + 1))),
            **kwargs,
        )
        self.solvers = {
            k: Solver(stepper, v, self.advector) for k, v in advectees.items()
        }

    def __getitem__(self, key):
        return self.solvers[key].advectee.get()

    def _apply_half_rhs(self, *, key, axis, g_times_dt_over_dxy):
        self[key][:] -= (
            g_times_dt_over_dxy
            * 0.5
            * self["h"]
            * np.gradient(self["h"] - self.bathymetry, axis=axis)
        )

    def _update_courant_numbers(self, *, axis, key, mask, dt_over_dxy):
        velocity = np.where(mask, np.nan, 0)
        momentum = self[key]
        np.divide(momentum, self["h"], where=mask, out=velocity)

        all = slice(None, None)
        all_but_last = slice(None, -1)
        all_but_first_and_last = slice(1, -1)

        velocity_at_cell_boundaries = (
            velocity[
                (
                    (all_but_last, all),
                    (all, all_but_last),
                )[axis]
            ]
            + np.diff(velocity, axis=axis) / 2
        )
        courant_number = self.advector.get_component(axis)[
            ((all_but_first_and_last, all), (all, all_but_first_and_last))[axis]
        ]
        courant_number[:] = velocity_at_cell_boundaries * dt_over_dxy[axis]
        assert np.amax(np.abs(courant_number)) <= 1

    def __call__(
        self, *, nt: int, g: float, dt_over_dxy: tuple, outfreq: int, eps: float = 1e-7
    ):
        output = {k: [] for k in self.solvers.keys()}
        for it in range(nt + 1):
            if it != 0:
                mask = self["h"] > eps
                for axis, key in enumerate(("uh", "vh")):
                    self._update_courant_numbers(
                        axis=axis, key=key, mask=mask, dt_over_dxy=dt_over_dxy
                    )
                self.solvers["h"].advance(n_steps=1)
                for axis, key in enumerate(("uh", "vh")):
                    self._apply_half_rhs(
                        key=key, axis=axis, g_times_dt_over_dxy=g * dt_over_dxy[axis]
                    )
                    self.solvers[key].advance(n_steps=1)
                    self._apply_half_rhs(
                        key=key, axis=axis, g_times_dt_over_dxy=g * dt_over_dxy[axis]
                    )
            if it % outfreq == 0:
                for key in self.solvers.keys():
                    output[key].append(self[key].copy())
        return output
