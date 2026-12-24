"""Named donor packets, conservative overlaps and interval integration.

A marked packet is not automatically a material packet: a positive part of a
signed ambient-carrier anomaly cannot be injected as though it were released
mixture.  Production scoring can therefore require explicit donor metadata
showing that the packet has a material mixture basis.  A horizontal receiver
accepts px/py; vertical impulse is audited separately.
"""
from pathlib import Path
import json
import math
import numpy as np


_MATERIAL_PACKET_CLOSURE = "degali.material-packet-closure.v1"


def _material_packet_provenance(handle, *, require: bool) -> dict | None:
    """Validate the declared material basis before a dense receiver uses it.

    The v1 marked-packet schema may be generated from a signed ambient mass
    anomaly.  Its positive part alone is not a conservative material stream:
    the cancelling ambient return flux and the state needed to identify a
    dense branch have been discarded.  Such a history remains useful for an
    audit, but must not silently become a density-current boundary condition.
    """

    if not isinstance(require, bool):
        raise TypeError("require_material_packet_provenance must be boolean")
    try:
        metadata = json.loads(handle.attrs.get("metadata_json", "{}"))
    except (TypeError, json.JSONDecodeError) as error:
        raise ValueError("handoff metadata_json is not valid JSON") from error
    closure = metadata.get("dense_layer_packet_material_closure")
    if closure is None and not require:
        return None
    if not isinstance(closure, dict):
        raise ValueError(
            "dense-layer receiver requires explicit material-packet closure; "
            "the donor may contain only a signed ambient anomaly"
        )
    required = {
        "schema": _MATERIAL_PACKET_CLOSURE,
        "mixture_mass_flux_basis": "material_flux",
        "signed_ambient_return_flux_accounted": True,
        "thermodynamic_state_available": True,
    }
    for name, expected in required.items():
        if closure.get(name) != expected:
            raise ValueError(
                "dense-layer receiver requires a material-flux closure with "
                "ambient return and thermodynamic state accounted"
            )
    return dict(closure)


class Hdf5DenseLayerPacketSource:
    """Return interval-mean rates [mixture, species, px, py] per y bin."""

    def __init__(self, path: str | Path, *, target_y_edges_m: np.ndarray,
                 require_material_packet_provenance: bool = False) -> None:
        import h5py
        self.path = Path(path).resolve()
        self.calls = 0
        self.integrated_species_mass_kg = 0.0
        self.integrated_total_mass_kg = 0.0
        self.integrated_horizontal_momentum_kg_m_s = np.zeros(2)
        self.discarded_vertical_impulse_kg_m_s = 0.0
        self.absolute_discarded_vertical_impulse_kg_m_s = 0.0
        self.omitted_species_mass_kg = 0.0
        self.material_packet_provenance = None
        with h5py.File(self.path, 'r') as handle:
            if handle.attrs.get('dense_layer_packet_schema') != 'degali.marked-layer-donor-packet.v1':
                raise ValueError('handoff lacks named donor x/y momentum; regenerate donor packets')
            self.material_packet_provenance = _material_packet_provenance(
                handle, require=require_material_packet_provenance)
            self.time_s = np.asarray(handle['time_s'][:],float)
            if (self.time_s.ndim != 1 or self.time_s.size<2
                    or np.any(~np.isfinite(self.time_s)) or np.any(np.diff(self.time_s)<=0)):
                raise ValueError('handoff time history must be finite and increasing')
            self.source_z_edges_m = np.asarray(handle['source_z_edges_m'][:],float)
            self.source_y_edges_m = np.asarray(handle['source_y_edges_m'][:],float)
            self.target_y_edges_m = np.asarray(target_y_edges_m,float)
            for edges in (self.source_z_edges_m,self.source_y_edges_m,self.target_y_edges_m):
                if (edges.ndim!=1 or len(edges)<2 or np.any(~np.isfinite(edges))
                        or np.any(np.diff(edges)<=0)):
                    raise ValueError('interface edges must be finite and strictly increasing')
            overlap = np.maximum(0.,np.minimum(self.target_y_edges_m[1:,None],
                self.source_y_edges_m[None,1:])-np.maximum(self.target_y_edges_m[:-1,None],
                self.source_y_edges_m[None,:-1]))
            dz, source_dy = np.diff(self.source_z_edges_m), np.diff(self.source_y_edges_m)
            fields = []
            for name in ('mixture_mass_flux_kg_m2_s','species_mass_flux_kg_m2_s',
                         'momentum_x_flux_pa','momentum_y_flux_pa','momentum_z_flux_pa'):
                values = np.asarray(handle['dense_layer_packet/'+name][:],float)
                if values.shape != (len(self.time_s),len(dz),len(source_dy)) or np.any(~np.isfinite(values)):
                    raise ValueError('donor packet fields must match the finite time/z/y grid')
                collapsed = np.sum(values*dz[None,:,None],axis=1)
                fields.append(collapsed @ overlap.T)
                if name == 'species_mass_flux_kg_m2_s':
                    omitted = collapsed @ (source_dy-overlap.sum(axis=0))
        self._rates = np.asarray(fields)
        if np.min(self._rates[:2]) < -1e-10 or np.max(self._rates[1]-self._rates[0])>1e-10:
            raise ValueError('one-way layer donor packets must have 0 <= species <= mixture')
        # Sixth component is a scalar audit ledger, stored in the first bin.
        audit = np.zeros_like(self._rates[:1]); audit[0,:,0] = omitted
        self._rates = np.concatenate((self._rates,audit),axis=0)
        dt = np.diff(self.time_s)
        self._integrals = np.concatenate((np.zeros_like(self._rates[:,:1]),
            np.cumsum(.5*(self._rates[:,1:]+self._rates[:,:-1])*dt[None,:,None],axis=1)),axis=1)
        abs_step = self._absolute_linear_integral(self._rates[4,:-1],self._rates[4,1:],dt[:,None])
        self._absolute_vertical_integrals = np.concatenate((np.zeros_like(self._rates[4,:1]),
            np.cumsum(abs_step,axis=0)),axis=0)

    @staticmethod
    def _absolute_linear_integral(a,b,delta):
        ordinary = .5*delta*(np.abs(a)+np.abs(b))
        split = np.divide(delta*(a*a+b*b),2*np.abs(b-a),out=ordinary.copy(),where=np.abs(b-a)>0)
        return np.where(a*b<0,split,ordinary)

    def _integral_at(self, query: float):
        value = float(query)
        tol = 1e-10*max(1.,abs(value))
        if value<self.time_s[0]-tol or value>self.time_s[-1]+tol:
            raise ValueError('requested interval is outside the complete donor history')
        value = np.clip(value,self.time_s[0],self.time_s[-1])
        k = min(max(int(np.searchsorted(self.time_s,value,side='right'))-1,0),len(self.time_s)-2)
        delta = value-self.time_s[k]
        slope = (self._rates[:,k+1]-self._rates[:,k])/(self.time_s[k+1]-self.time_s[k])
        integral = self._integrals[:,k]+delta*self._rates[:,k]+.5*delta*delta*slope
        a = self._rates[4,k]
        absolute = self._absolute_vertical_integrals[k]+self._absolute_linear_integral(a,a+slope[4]*delta,delta)
        return integral,absolute

    def __call__(self,time_s:float,dt_s:float,ny:int,cell_size_m:float)->np.ndarray:
        if not math.isfinite(float(time_s)) or not math.isfinite(float(dt_s)) or dt_s<=0:
            raise ValueError('interface time must be finite and dt positive')
        if not math.isfinite(float(cell_size_m)) or cell_size_m<=0:
            raise ValueError('interface cell size must be positive and finite')
        if ny!=len(self.target_y_edges_m)-1:
            raise ValueError('interface callback ny does not match target edges')
        if not np.allclose(np.diff(self.target_y_edges_m),cell_size_m,rtol=1e-12,atol=1e-12):
            raise ValueError('receiving layer cell size must match target y-bin widths')
        left,left_abs = self._integral_at(time_s)
        right,right_abs = self._integral_at(time_s+dt_s)
        packet = right-left
        self.calls += 1
        self.integrated_total_mass_kg += float(packet[0].sum())
        self.integrated_species_mass_kg += float(packet[1].sum())
        self.integrated_horizontal_momentum_kg_m_s += packet[2:4].sum(axis=1)
        self.discarded_vertical_impulse_kg_m_s += float(packet[4].sum())
        self.absolute_discarded_vertical_impulse_kg_m_s += float((right_abs-left_abs).sum())
        self.omitted_species_mass_kg += float(packet[5].sum())
        return packet[:4]/float(dt_s)

    def close(self):
        """No handle remains after loading the collapsed donor history."""

    def __enter__(self):
        return self

    def __exit__(self,*args):
        self.close()


class Hdf5MultilayerPacketSource:
    """Conservatively map a donor packet into a receiver's fixed z layers.

    Unlike :class:`Hdf5DenseLayerPacketSource`, this adapter does not collapse
    the donor z coordinate before the layer solve.  It transports the four
    quantities the hydrostatic receiver can actually evolve (mixture, species,
    and horizontal x/y momentum).  The donor ``p_z`` remains an explicit audit
    only: accepting it here would falsely imply that a receiver with no
    vertical-momentum state has retained it.
    """

    _FIELDS = (
        'mixture_mass_flux_kg_m2_s', 'species_mass_flux_kg_m2_s',
        'momentum_x_flux_pa', 'momentum_y_flux_pa', 'momentum_z_flux_pa',
    )

    def __init__(self, path: str | Path, *, target_z_edges_m: np.ndarray,
                 target_y_edges_m: np.ndarray,
                 require_material_packet_provenance: bool = False) -> None:
        import h5py
        self.path = Path(path).resolve()
        self.calls = 0
        self.integrated_species_mass_kg = 0.0
        self.integrated_total_mass_kg = 0.0
        self.integrated_horizontal_momentum_kg_m_s = np.zeros(2)
        self.discarded_vertical_impulse_kg_m_s = 0.0
        self.absolute_discarded_vertical_impulse_kg_m_s = 0.0
        self.omitted_species_mass_kg = 0.0
        self.material_packet_provenance = None
        with h5py.File(self.path, 'r') as handle:
            if handle.attrs.get('dense_layer_packet_schema') != 'degali.marked-layer-donor-packet.v1':
                raise ValueError('handoff lacks named donor x/y/z momentum; regenerate donor packets')
            self.material_packet_provenance = _material_packet_provenance(
                handle, require=require_material_packet_provenance)
            self.time_s = np.asarray(handle['time_s'][:], float)
            if (self.time_s.ndim != 1 or self.time_s.size < 2
                    or np.any(~np.isfinite(self.time_s)) or np.any(np.diff(self.time_s) <= 0.0)):
                raise ValueError('handoff time history must be finite and increasing')
            self.source_z_edges_m = np.asarray(handle['source_z_edges_m'][:], float)
            self.source_y_edges_m = np.asarray(handle['source_y_edges_m'][:], float)
            self.target_z_edges_m = np.asarray(target_z_edges_m, float)
            self.target_y_edges_m = np.asarray(target_y_edges_m, float)
            for edges in (self.source_z_edges_m, self.source_y_edges_m,
                          self.target_z_edges_m, self.target_y_edges_m):
                if (edges.ndim != 1 or len(edges) < 2 or np.any(~np.isfinite(edges))
                        or np.any(np.diff(edges) <= 0.0)):
                    raise ValueError('interface edges must be finite and strictly increasing')
            overlap_z = np.maximum(0., np.minimum(self.target_z_edges_m[1:, None],
                self.source_z_edges_m[None, 1:]) - np.maximum(self.target_z_edges_m[:-1, None],
                self.source_z_edges_m[None, :-1]))
            overlap_y = np.maximum(0., np.minimum(self.target_y_edges_m[1:, None],
                self.source_y_edges_m[None, 1:]) - np.maximum(self.target_y_edges_m[:-1, None],
                self.source_y_edges_m[None, :-1]))
            source_dz, source_dy = np.diff(self.source_z_edges_m), np.diff(self.source_y_edges_m)
            fields = []
            for name in self._FIELDS:
                values = np.asarray(handle['dense_layer_packet/' + name][:], float)
                expected = (len(self.time_s), len(source_dz), len(source_dy))
                if values.shape != expected or np.any(~np.isfinite(values)):
                    raise ValueError('donor packet fields must match the finite time/z/y grid')
                fields.append(np.einsum('az,tzy,by->tab', overlap_z, values, overlap_y))
                if name == 'species_mass_flux_kg_m2_s':
                    covered_area = overlap_z.sum(axis=0)[:, None] * overlap_y.sum(axis=0)[None, :]
                    omitted = np.einsum('tzy,zy->t', values, source_dz[:, None] * source_dy[None, :] - covered_area)
        self._rates = np.asarray(fields)
        if np.min(self._rates[:2]) < -1e-10 or np.max(self._rates[1] - self._rates[0]) > 1e-10:
            raise ValueError('one-way layer donor packets must have 0 <= species <= mixture')
        self._omitted_species_rate = omitted
        dt = np.diff(self.time_s)
        self._integrals = np.concatenate((np.zeros_like(self._rates[:, :1]),
            np.cumsum(.5 * (self._rates[:, 1:] + self._rates[:, :-1]) * dt[None, :, None, None], axis=1)), axis=1)
        self._omitted_integrals = np.concatenate((np.zeros(1), np.cumsum(.5 * (omitted[1:] + omitted[:-1]) * dt)))
        absolute = Hdf5DenseLayerPacketSource._absolute_linear_integral(
            self._rates[4, :-1], self._rates[4, 1:], dt[:, None, None])
        self._absolute_vertical_integrals = np.concatenate((np.zeros_like(self._rates[4, :1]),
            np.cumsum(absolute, axis=0)), axis=0)

    def _integral_at(self, query: float):
        value = float(query)
        tol = 1e-10 * max(1., abs(value))
        if value < self.time_s[0] - tol or value > self.time_s[-1] + tol:
            raise ValueError('requested interval is outside the complete donor history')
        value = np.clip(value, self.time_s[0], self.time_s[-1])
        k = min(max(int(np.searchsorted(self.time_s, value, side='right')) - 1, 0), len(self.time_s) - 2)
        delta = value - self.time_s[k]
        slope = (self._rates[:, k + 1] - self._rates[:, k]) / (self.time_s[k + 1] - self.time_s[k])
        integral = self._integrals[:, k] + delta * self._rates[:, k] + .5 * delta * delta * slope
        omitted_slope = (self._omitted_species_rate[k + 1] - self._omitted_species_rate[k]) / (self.time_s[k + 1] - self.time_s[k])
        omitted = self._omitted_integrals[k] + delta * self._omitted_species_rate[k] + .5 * delta * delta * omitted_slope
        a = self._rates[4, k]
        absolute = self._absolute_vertical_integrals[k] + Hdf5DenseLayerPacketSource._absolute_linear_integral(a, a + slope[4] * delta, delta)
        return integral, absolute, omitted

    def __call__(self, time_s: float, dt_s: float, nz: int, ny: int,
                 cell_size_m: float, vertical_cell_size_m: float) -> np.ndarray:
        if not math.isfinite(float(time_s)) or not math.isfinite(float(dt_s)) or dt_s <= 0.0:
            raise ValueError('interface time must be finite and dt positive')
        if (not math.isfinite(float(cell_size_m)) or cell_size_m <= 0.0
                or not math.isfinite(float(vertical_cell_size_m)) or vertical_cell_size_m <= 0.0):
            raise ValueError('interface cell sizes must be positive and finite')
        if nz != len(self.target_z_edges_m) - 1 or ny != len(self.target_y_edges_m) - 1:
            raise ValueError('interface callback grid does not match target edges')
        if (not np.allclose(np.diff(self.target_y_edges_m), cell_size_m, rtol=1e-12, atol=1e-12)
                or not np.allclose(np.diff(self.target_z_edges_m), vertical_cell_size_m, rtol=1e-12, atol=1e-12)):
            raise ValueError('receiving layer cell sizes must match target bin widths')
        left, left_abs, left_omitted = self._integral_at(time_s)
        right, right_abs, right_omitted = self._integral_at(time_s + dt_s)
        packet = right - left
        self.calls += 1
        self.integrated_total_mass_kg += float(packet[0].sum())
        self.integrated_species_mass_kg += float(packet[1].sum())
        self.integrated_horizontal_momentum_kg_m_s += packet[2:4].sum(axis=(1, 2))
        self.discarded_vertical_impulse_kg_m_s += float(packet[4].sum())
        self.absolute_discarded_vertical_impulse_kg_m_s += float((right_abs - left_abs).sum())
        self.omitted_species_mass_kg += float(right_omitted - left_omitted)
        return packet[:4] / float(dt_s)

    def close(self):
        """No handle remains after loading the remapped donor history."""

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


class Hdf5SpeciesFluxInletSource:
    """Conservatively remap a donor species flux to a scalar 3-D inlet.

    This is deliberately *not* a dense-layer packet.  At a plane far enough
    downstream for most cells to contain an extremely dilute tracer, the
    carrier-air throughflow is not a material parcel that may be injected into
    a gravity-current receiver.  A scalar finite-volume receiver instead
    needs the non-negative species mass flux density at its x-min boundary.

    The returned value has units kg m^-2 s^-1 and is appropriate for
    ``FastObstacleTransport3D``'s ``interface_inlet_flux_callback``.  The
    source reports every integrated species kilogram and fails closed on a
    donor containing reverse species flux, because that one-way inlet API
    cannot represent it without a two-way interface.
    """

    def __init__(self, path: str | Path, *, target_z_edges_m: np.ndarray,
                 target_y_edges_m: np.ndarray) -> None:
        import h5py

        self.path = Path(path).resolve()
        self.calls = 0
        self.integrated_species_mass_kg = 0.0
        self.omitted_species_mass_kg = 0.0
        with h5py.File(self.path, "r") as handle:
            self.time_s = np.asarray(handle["time_s"][:], dtype=float)
            if (
                self.time_s.ndim != 1 or self.time_s.size < 2
                or np.any(~np.isfinite(self.time_s))
                or np.any(np.diff(self.time_s) <= 0.0)
            ):
                raise ValueError("handoff time history must be finite and increasing")
            self.source_z_edges_m = np.asarray(
                handle["source_z_edges_m"][:], dtype=float,
            )
            self.source_y_edges_m = np.asarray(
                handle["source_y_edges_m"][:], dtype=float,
            )
            self.target_z_edges_m = np.asarray(target_z_edges_m, dtype=float)
            self.target_y_edges_m = np.asarray(target_y_edges_m, dtype=float)
            for edges in (
                self.source_z_edges_m, self.source_y_edges_m,
                self.target_z_edges_m, self.target_y_edges_m,
            ):
                if (
                    edges.ndim != 1 or edges.size < 2
                    or np.any(~np.isfinite(edges))
                    or np.any(np.diff(edges) <= 0.0)
                ):
                    raise ValueError("interface edges must be finite and strictly increasing")
            source_dz = np.diff(self.source_z_edges_m)
            source_dy = np.diff(self.source_y_edges_m)
            expected = (self.time_s.size, source_dz.size, source_dy.size)
            values = np.asarray(
                handle["species_mass_flux_kg_m2_s"][:], dtype=float,
            )
            if values.shape != expected or np.any(~np.isfinite(values)):
                raise ValueError(
                    "donor species flux must match the finite time/z/y grid"
                )
            tolerance = 1.0e-12 * max(1.0, float(np.max(np.abs(values))))
            if np.any(values < -tolerance):
                raise ValueError(
                    "scalar inlet cannot represent reverse species flux; "
                    "use a bidirectional interface"
                )
            values = np.maximum(values, 0.0)

        overlap_z = np.maximum(
            0.0,
            np.minimum(self.target_z_edges_m[1:, None], self.source_z_edges_m[None, 1:])
            - np.maximum(self.target_z_edges_m[:-1, None], self.source_z_edges_m[None, :-1]),
        )
        overlap_y = np.maximum(
            0.0,
            np.minimum(self.target_y_edges_m[1:, None], self.source_y_edges_m[None, 1:])
            - np.maximum(self.target_y_edges_m[:-1, None], self.source_y_edges_m[None, :-1]),
        )
        # First remap flux density to a target-bin mass rate, then divide by
        # its area only at the callback boundary where the scalar solver asks
        # for a flux density.
        self._rates = np.einsum("az,tzy,by->tab", overlap_z, values, overlap_y)
        covered_area = (
            overlap_z.sum(axis=0)[:, None]
            * overlap_y.sum(axis=0)[None, :]
        )
        self._omitted_rate = np.einsum(
            "tzy,zy->t", values,
            source_dz[:, None] * source_dy[None, :] - covered_area,
        )
        dt = np.diff(self.time_s)
        self._integrals = np.concatenate((
            np.zeros_like(self._rates[:1]),
            np.cumsum(
                0.5 * (self._rates[1:] + self._rates[:-1])
                * dt[:, None, None],
                axis=0,
            ),
        ), axis=0)
        self._omitted_integrals = np.concatenate((
            np.zeros(1),
            np.cumsum(0.5 * (self._omitted_rate[1:] + self._omitted_rate[:-1]) * dt),
        ))
        self._target_area = (
            np.diff(self.target_z_edges_m)[:, None]
            * np.diff(self.target_y_edges_m)[None, :]
        )

    def _integral_at(self, query: float) -> tuple[np.ndarray, float]:
        value = float(query)
        tolerance = 1.0e-10 * max(1.0, abs(value))
        if value < self.time_s[0] - tolerance or value > self.time_s[-1] + tolerance:
            raise ValueError("requested interval is outside the complete donor history")
        value = np.clip(value, self.time_s[0], self.time_s[-1])
        index = min(
            max(int(np.searchsorted(self.time_s, value, side="right")) - 1, 0),
            self.time_s.size - 2,
        )
        delta = value - self.time_s[index]
        interval = self.time_s[index + 1] - self.time_s[index]
        slope = (self._rates[index + 1] - self._rates[index]) / interval
        integral = self._integrals[index] + delta * self._rates[index] + 0.5 * delta * delta * slope
        omitted_slope = (
            self._omitted_rate[index + 1] - self._omitted_rate[index]
        ) / interval
        omitted = (
            self._omitted_integrals[index] + delta * self._omitted_rate[index]
            + 0.5 * delta * delta * omitted_slope
        )
        return integral, float(omitted)

    def __call__(self, time_s: float, dt_s: float, nz: int, ny: int,
                 cell_size_m: float, vertical_cell_size_m: float) -> np.ndarray:
        if not math.isfinite(float(time_s)) or not math.isfinite(float(dt_s)) or dt_s <= 0.0:
            raise ValueError("interface time must be finite and dt positive")
        if (
            not math.isfinite(float(cell_size_m)) or cell_size_m <= 0.0
            or not math.isfinite(float(vertical_cell_size_m))
            or vertical_cell_size_m <= 0.0
        ):
            raise ValueError("interface cell sizes must be positive and finite")
        if (
            nz != self._target_area.shape[0] or ny != self._target_area.shape[1]
            or not np.allclose(np.diff(self.target_y_edges_m), cell_size_m, rtol=1e-12, atol=1e-12)
            or not np.allclose(np.diff(self.target_z_edges_m), vertical_cell_size_m, rtol=1e-12, atol=1e-12)
        ):
            raise ValueError("interface callback grid does not match target edges")
        left, left_omitted = self._integral_at(time_s)
        right, right_omitted = self._integral_at(time_s + dt_s)
        packet = right - left
        self.calls += 1
        self.integrated_species_mass_kg += float(np.sum(packet))
        self.omitted_species_mass_kg += right_omitted - left_omitted
        return packet / (float(dt_s) * self._target_area)

    def close(self) -> None:
        """The history is loaded during construction; no open HDF handle remains."""

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


__all__ = [
    'Hdf5DenseLayerPacketSource', 'Hdf5MultilayerPacketSource',
    'Hdf5SpeciesFluxInletSource',
]
