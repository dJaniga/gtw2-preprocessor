"""Reader for the geological section file (geology.json).

The file defines a 1-D geological column: a stack of layers given by their
top/bottom depths (in metres, positive downwards, starting at 0 at the
surface), the rock filling each layer, and the rock material properties used
by GTW2 (heat conductivity, heat capacity, density, Darcy flux).
"""

from bisect import bisect_right
from dataclasses import dataclass

from . import InputError
from .util import get, load_json


@dataclass
class Material:
    name: str
    heat_cond: float  # W/(m K)
    heat_cap: float   # J/(kg K)
    density: float    # kg/m3
    darcy_flux: float = 0.0  # m/s

    @classmethod
    def from_dict(cls, name, data, where):
        return cls(
            name=name,
            heat_cond=get(data, "heat_cond", float, where=where),
            heat_cap=get(data, "heat_cap", float, where=where),
            density=get(data, "density", float, where=where),
            darcy_flux=get(data, "darcy_flux", float, default=0.0, where=where),
        )


@dataclass
class Layer:
    name: str
    rock: str            # material name, must exist in Geology.rocks
    top: float           # depth of layer top [m], positive down
    bottom: float        # depth of layer bottom [m]
    gradient: float      # geothermal gradient inside the layer [C/m]

    @property
    def thickness(self):
        return self.bottom - self.top


class Geology:
    def __init__(self, surface_temperature, layers, rocks):
        self.surface_temperature = surface_temperature
        self.layers = layers
        self.rocks = rocks
        self._tops = [layer.top for layer in layers]

    @classmethod
    def from_file(cls, path):
        data = load_json(path)
        where = str(path)

        surface_temperature = get(data, "surface_temperature", float,
                                  default=10.0, where=where)
        default_gradient = get(data, "geothermal_gradient", float,
                               default=0.03, where=where)

        rocks_raw = get(data, "rocks", dict, where=where)
        rocks = {}
        for name, props in rocks_raw.items():
            if not isinstance(props, dict):
                raise InputError(f"{where}: rock '{name}' must be an object")
            rocks[name] = Material.from_dict(name, props, f"{where}: rock '{name}'")
        if not rocks:
            raise InputError(f"{where}: 'rocks' must define at least one rock")

        layers_raw = get(data, "layers", list, where=where)
        if not layers_raw:
            raise InputError(f"{where}: 'layers' must define at least one layer")

        layers = []
        for i, raw in enumerate(layers_raw):
            lwhere = f"{where}: layers[{i}]"
            if not isinstance(raw, dict):
                raise InputError(f"{lwhere}: each layer must be an object")
            layer = Layer(
                name=get(raw, "name", str, default=f"layer-{i + 1}", where=lwhere),
                rock=get(raw, "rock", str, where=lwhere),
                top=get(raw, "top", float, where=lwhere),
                bottom=get(raw, "bottom", float, where=lwhere),
                gradient=get(raw, "geothermal_gradient", float,
                             default=default_gradient, where=lwhere),
            )
            if layer.bottom <= layer.top:
                raise InputError(
                    f"{lwhere} ('{layer.name}'): bottom ({layer.bottom}) must be "
                    f"deeper than top ({layer.top})"
                )
            if layer.rock not in rocks:
                raise InputError(
                    f"{lwhere} ('{layer.name}'): rock '{layer.rock}' is not "
                    f"defined in 'rocks' (available: {', '.join(rocks)})"
                )
            layers.append(layer)

        layers.sort(key=lambda layer: layer.top)
        if abs(layers[0].top) > 1e-9:
            raise InputError(
                f"{where}: the first layer must start at depth 0, "
                f"got {layers[0].top}"
            )
        for above, below in zip(layers, layers[1:]):
            if abs(above.bottom - below.top) > 1e-6:
                raise InputError(
                    f"{where}: layers '{above.name}' and '{below.name}' do not "
                    f"connect: {above.bottom} vs {below.top} (no gaps or "
                    f"overlaps allowed)"
                )

        return cls(surface_temperature, layers, rocks)

    @property
    def max_depth(self):
        return self.layers[-1].bottom

    def layer_at(self, depth):
        """Layer containing ``depth`` (convention: top <= depth < bottom)."""
        if depth < -1e-9 or depth > self.max_depth + 1e-9:
            raise InputError(
                f"well reaches depth {depth:.1f} m but the geological column "
                f"only covers 0 - {self.max_depth:.1f} m; extend geology.json"
            )
        index = min(bisect_right(self._tops, depth) - 1, len(self.layers) - 1)
        return self.layers[max(index, 0)]

    def boundaries(self):
        """Sorted interior layer boundaries (excluding surface and base)."""
        return [layer.top for layer in self.layers[1:]]

    def temperature_at(self, depth):
        """Undisturbed rock temperature at ``depth`` from the gradients."""
        temp = self.surface_temperature
        for layer in self.layers:
            if depth <= layer.top:
                break
            covered = min(depth, layer.bottom) - layer.top
            temp += layer.gradient * covered
        return temp
