"""Manage constants and datatypes.

The Constant object provides a programmatic way to define constant strings,
and associated data types. Constant strings are natually grouped, expressed
hierarchically, and avoid repitition.

# example

```python
class Common(Constant):
    pass

class Nested(Constant):
    pass

class Inner(Constant):
    pass

common_constants = Common(('foo', 'bar', 'baz'))
_inner_constants = Inner(('foo', {'bar': int}))
nested_constants = Nested((_inner_constants, 'baz'))

assert common_constants.foo == 'common_foo'
assert common_constants.bar == 'common_bar'
assert common_constants.baz == 'common_baz'
assert common_constants.name == 'common'
assert common_constants.foo_dtype == str
assert common_constants.bar_dtype == str
assert common_constants.baz_dtype == str

assert nested_constants.baz == 'nested_baz'
assert nested_constants.inner.foo == 'nested_inner_foo'
assert nested_constants.inner.bar == 'nested_inner_bar'
assert nested_constants.baz_dtype == str
assert nested_constants.inner.foo_dtype == str
assert nested_constants.inner.bar_dtype == int
assert nested_constants.inner.name == 'nested_inner'
```
"""

from copy import deepcopy


class Constant(object):
    """Progammatic string literals, with optional dtype association"""

    _name = None
    _dispatch_map = None

    def __init__(self, items):
        self._init_name()
        self._init_dispatch()
        self._dispatch(items)

    def _init_name(self):
        self.name = self.__class__.__name__.lower().strip("_").split("_")[-1]

    def _init_dispatch(self):
        self._dispatch_map = {
            dict: self._from_dict,
            list: self._from_iterable,
            tuple: self._from_iterable,
            set: self._from_iterable,
            frozenset: self._from_iterable,
            Constant: self._from_constant,
            str: self._from_str,
        }

    def _dispatch(self, item):
        if isinstance(item, Constant):
            item_dtype = Constant
        else:
            item_dtype = type(item)

        if item_dtype in self._dispatch_map:
            self._dispatch_map[item_dtype](item)
        else:
            raise TypeError(f"Unsupported type: {item_dtype}")

    def _make_attr_value(self, item):
        return f"{self.name.lower()}_{item.lower()}"

    def _make_attr_name_dtype(self, item):
        return f"{item.lower()}_dtype"

    def _make_attr_name(self, item):
        return item

    def _set_attr(self, item, dtype):
        setattr(self, self._make_attr_name(item), self._make_attr_value(item))
        setattr(self, self._make_attr_name_dtype(item), dtype)

    def update_attr(self, attr, prefix):
        if isinstance(attr, Constant):
            attr._from_constant(attr)
        elif attr.endswith("_dtype"):
            return
        elif attr in ("name", "_dispatch_map"):
            return
        else:
            value = self.__dict__[attr]
            setattr(self, attr, f"{prefix.lower()}_{value}")

    def update_name(self, prefix):
        self.name = f"{prefix}_{self.name}"

    def _from_str(self, item):
        self._set_attr(item, str)

    def _from_dict(self, items):
        for item, dtype in items.items():
            self._set_attr(item, dtype)

    def _from_constant(self, items):
        items = deepcopy(items)
        setattr(self, items.name, items)
        prefix = self.name
        self._update(items, prefix)
        items.update_name(prefix)

    def _update(self, items, prefix):
        for k, v in list(items.__dict__.items()):
            if k == items.name:
                continue

            if isinstance(v, Constant):
                v.update_name(prefix)
                self._update(v, prefix)
            else:
                items.update_attr(k, prefix)

    def _from_iterable(self, items):
        for item in items:
            self._dispatch(item)

    def __repr__(self):
        return self.name
