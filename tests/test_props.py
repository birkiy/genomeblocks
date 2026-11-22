"""Props (04-pairs-architecture.md, ## Props) and freeze (README, Conventions: arrays are read-only)."""
import pickle
import re

import numpy as np
import pytest

from genomeblocks._props import Props, freeze


def _ro(values, dtype=None):
    """A read-only array built here, independently of freeze."""
    a = np.array(values, dtype=dtype)
    a.flags.writeable = False
    return a


def _assert_read_only(a):
    assert isinstance(a, np.ndarray)
    assert not a.flags.writeable
    with pytest.raises(ValueError, match="read-only"):
        a[...] = 0


# ---------------------------------------------------------------- freeze

def test_freeze_shares_a_read_only_array_without_dtype():
    a = _ro([1, 2, 3], np.int8)
    assert freeze(a) is a


@pytest.mark.parametrize("dtype", [np.float64, "float64", np.dtype("float64"), float])
def test_freeze_shares_a_read_only_array_of_the_requested_dtype(dtype):
    a = _ro([0.5, 1.5])
    assert freeze(a, dtype) is a


def test_freeze_copies_a_writable_array_and_leaves_it_writable_and_unchanged():
    a = np.array([3, 1, 2], dtype=np.int32)
    out = freeze(a)
    assert out is not a and not np.shares_memory(out, a)
    assert out.dtype == np.int32
    np.testing.assert_array_equal(out, [3, 1, 2])
    _assert_read_only(out)
    assert a.flags.writeable
    np.testing.assert_array_equal(a, [3, 1, 2])
    a[0] = 99                                    # the caller's later edit does not reach the copy
    np.testing.assert_array_equal(out, [3, 1, 2])


def test_freeze_copies_a_writable_array_even_of_the_requested_dtype():
    a = np.array([1.0, 2.0])
    out = freeze(a, np.float64)
    assert out is not a and not np.shares_memory(out, a)
    _assert_read_only(out)
    assert a.flags.writeable


def test_freeze_casts_a_read_only_array_of_another_dtype_into_a_new_array():
    a = _ro([1, 2, 3], np.int32)
    out = freeze(a, np.float64)
    assert out is not a
    assert out.dtype == np.float64
    np.testing.assert_array_equal(out, [1.0, 2.0, 3.0])
    _assert_read_only(out)
    assert a.dtype == np.int32
    np.testing.assert_array_equal(a, [1, 2, 3])


def test_freeze_casts_a_writable_array_of_another_dtype_and_leaves_it_alone():
    a = np.array([4, 5], dtype=np.int64)
    out = freeze(a, np.float32)
    assert out.dtype == np.float32 and not np.shares_memory(out, a)
    np.testing.assert_array_equal(out, [4.0, 5.0])
    _assert_read_only(out)
    assert a.flags.writeable and a.dtype == np.int64


@pytest.mark.parametrize("values", [[1, 2, 3], [0.5, 2.0], [True, False], ["a", "bc"], (7, 8)])
def test_freeze_of_a_list_keeps_numpy_inference(values):
    out = freeze(values)
    assert out.dtype == np.asarray(values).dtype
    np.testing.assert_array_equal(out, np.asarray(values))
    _assert_read_only(out)


def test_freeze_of_a_list_with_dtype():
    out = freeze([1, 2], np.uint16)
    assert out.dtype == np.uint16
    np.testing.assert_array_equal(out, [1, 2])
    _assert_read_only(out)


def test_freeze_result_rejects_writes():
    out = freeze(np.zeros(3))
    with pytest.raises(ValueError, match="read-only"):
        out[1] = 5.0
    with pytest.raises(ValueError, match="read-only"):
        out += 1


# ---------------------------------------------------------------- Props: storing values

def _store_ctor(p, k, v):
    return Props({**p, k: v}, frozen=p.frozen)


def _store_item(p, k, v):
    p[k] = v
    return p


def _store_attr(p, k, v):
    setattr(p, k, v)
    return p


def _store_update_mapping(p, k, v):
    p.update({k: v})
    return p


def _store_update_kwargs(p, k, v):
    p.update(**{k: v})
    return p


def _store_update_pairs(p, k, v):
    p.update([(k, v)])
    return p


def _store_setdefault(p, k, v):
    p.setdefault(k, v)
    return p


def _store_ior(p, k, v):
    q = p
    q |= {k: v}
    assert q is p                                # |= updates in place
    return p


STORES = [_store_ctor, _store_item, _store_attr, _store_update_mapping,
          _store_update_kwargs, _store_update_pairs, _store_setdefault, _store_ior]


@pytest.mark.parametrize("store", STORES, ids=lambda f: f.__name__[7:])
def test_every_store_shares_a_read_only_array(store):
    a = _ro([1, 2, 3], np.int16)
    p = store(Props({}), "x", a)
    assert p["x"] is a


@pytest.mark.parametrize("store", STORES, ids=lambda f: f.__name__[7:])
def test_every_store_copies_a_writable_array_once_and_freezes_the_copy(store):
    a = np.array([1.5, 2.5, 3.5], dtype=np.float32)
    p = store(Props({}), "x", a)
    got = p["x"]
    assert got is not a and not np.shares_memory(got, a)
    assert got.dtype == np.float32                       # no coercion
    np.testing.assert_array_equal(got, [1.5, 2.5, 3.5])
    _assert_read_only(got)
    assert a.flags.writeable                             # caller's array stays writable
    a[:] = 0
    np.testing.assert_array_equal(p["x"], [1.5, 2.5, 3.5])


@pytest.mark.parametrize("store", STORES, ids=lambda f: f.__name__[7:])
def test_every_store_turns_a_list_into_a_read_only_array(store):
    values = [4, 5, 6]
    p = store(Props({}), "x", values)
    got = p["x"]
    assert got.dtype == np.asarray(values).dtype
    np.testing.assert_array_equal(got, values)
    _assert_read_only(got)
    assert values == [4, 5, 6]


def test_a_scalar_goes_through_asarray():
    p = Props({})
    p["s"] = 5
    got = p["s"]
    assert isinstance(got, np.ndarray) and got.shape == () and got == 5
    assert not got.flags.writeable


def test_getitem_and_getattr_hand_out_the_stored_array_itself():
    p = Props({"w": np.array([1.0, 2.0])})
    assert p["w"] is p["w"]
    assert p.w is p["w"]
    assert p.get("w") is p["w"]
    with pytest.raises(ValueError, match="read-only"):
        p["w"][:] = 0
    with pytest.raises(ValueError, match="read-only"):
        p.w[0] = 7
    np.testing.assert_array_equal(p["w"], [1.0, 2.0])


def test_a_column_is_replaced_not_edited():
    a = _ro([1, 2, 3])
    p = Props({"w": a})
    q = Props(p)                                         # another holder of the same array
    p["w"] = np.zeros(3)
    assert p["w"].dtype == np.float64 and not p["w"].any()
    assert q["w"] is a                                   # the other holder still sees the old column
    np.testing.assert_array_equal(a, [1, 2, 3])


def test_no_dtype_coercion_no_length_check_no_validation():
    cols = {
        "i8": _ro([1, -2], np.int8),
        "u4": np.array([1, 2, 3], dtype=np.uint32),
        "f4": np.array([0.25], dtype=np.float32),
        "b": [True, False, True, True],
        "s": ["gene1", "g2"],
        "m": np.arange(6, dtype=np.int16).reshape(2, 3),
        "nan": [np.nan, np.inf],
    }
    p = Props(cols)
    for k, v in cols.items():
        want = np.asarray(v)
        assert p[k].dtype == want.dtype, k
        assert p[k].shape == want.shape, k
        np.testing.assert_array_equal(p[k], want)
        assert not p[k].flags.writeable, k
    assert p["i8"] is cols["i8"]
    assert list(p) == list(cols)                         # insertion order of a dict


def test_props_is_a_dict_whose_keys_are_only_the_mapping_keys():
    p = Props({"a": [1], "b": [2]}, frozen=("a",))
    assert isinstance(p, dict)
    assert sorted(p) == ["a", "b"] and len(p) == 2       # frozen keys are not stored as items
    assert "a" in p and "c" not in p


def test_building_from_a_props_shares_its_arrays_and_not_its_frozen_keys():
    p = Props({"a": [1, 2], "b": [3]}, frozen=("a",))
    q = Props(p)
    assert q["a"] is p["a"] and q["b"] is p["b"]
    assert q.frozen == frozenset()
    q["a"] = [9]                                         # free in q
    np.testing.assert_array_equal(p["a"], [1, 2])


# ---------------------------------------------------------------- __getattr__ / __setattr__

def test_getattr_reads_the_item():
    p = Props({"w": [1.0], "gene_name": ["A"]})
    assert p.w is p["w"] and p.gene_name is p["gene_name"]


def test_getattr_missing_key_raises_attribute_error_so_hasattr_works():
    p = Props({"w": [1.0]})
    with pytest.raises(AttributeError, match="missing_col") as e:
        p.missing_col
    assert not isinstance(e.value, KeyError)
    assert hasattr(p, "w") and not hasattr(p, "missing_col")
    assert getattr(p, "missing_col", "dflt") == "dflt"
    with pytest.raises(KeyError):
        p["missing_col"]


def test_setattr_stores_an_item_never_an_instance_attribute():
    p = Props({})
    assert p.__setattr__("x", [1, 2]) is None
    assert "x" in p and list(p) == ["x"]
    np.testing.assert_array_equal(p["x"], [1, 2])
    assert not p["x"].flags.writeable
    assert "x" not in getattr(p, "__dict__", {})
    p.x = [3]                                            # rebinding a free key replaces the item
    np.testing.assert_array_equal(p["x"], [3])
    assert len(p) == 1


def test_dict_method_names_are_items_only_by_subscript():
    p = Props({"items": [1, 2], "keys": [3]})
    assert callable(p.items) and callable(p.keys)
    np.testing.assert_array_equal(p["items"], [1, 2])
    p.update = 5
    assert sorted(p) == ["items", "keys", "update"]
    assert p["update"] == 5
    assert callable(p.update)                            # still the bound method
    p.update({"z": [0]})
    assert "z" in p


def test_frozen_property_wins_over_an_item_named_frozen():
    p = Props({"frozen": [1, 2]}, frozen=("frozen",))
    assert p.frozen == frozenset({"frozen"})
    np.testing.assert_array_equal(p["frozen"], [1, 2])


# ---------------------------------------------------------------- frozen keys

@pytest.mark.parametrize("given", [(), ("span", "tss"), ["span", "tss"], {"span", "tss"},
                                   frozenset({"span", "tss"})])
def test_frozen_reads_back_as_a_frozenset(given):
    p = Props({"span": [0, 1], "tss": [1, 0], "name": ["a", "b"]}, frozen=given)
    assert isinstance(p.frozen, frozenset)
    assert p.frozen == frozenset(given)


def test_frozen_defaults_to_empty():
    p = Props({"a": [1]})
    assert p.frozen == frozenset() and isinstance(p.frozen, frozenset)
    p["a"] = [2]
    del p["a"]
    assert len(p) == 0


def test_assigning_p_frozen_stores_an_item_and_cannot_unfreeze():
    span = _ro([0])
    p = Props({"span": span}, frozen=("span",))
    p.frozen = []
    assert list(p) == ["span", "frozen"]
    stored = p["frozen"]
    assert isinstance(stored, np.ndarray) and stored.shape == (0,)
    assert stored.dtype == np.asarray([]).dtype
    assert not stored.flags.writeable
    assert p.frozen == frozenset({"span"}) and isinstance(p.frozen, frozenset)
    with pytest.raises(ValueError, match="span"):
        p["span"] = [1]
    assert p["span"] is span
    p.frozen = [1, 2]                                    # "frozen" is a free item: rebinding works
    np.testing.assert_array_equal(p["frozen"], [1, 2])
    assert not p["frozen"].flags.writeable
    assert p.frozen == frozenset({"span"})


@pytest.mark.parametrize("mapping, frozen", [({"a": [1]}, ("a", "ghost")), ({}, ("ghost",))])
def test_frozen_name_missing_from_the_mapping_raises_at_construction(mapping, frozen):
    with pytest.raises(ValueError, match="ghost"):
        Props(mapping, frozen=frozen)


def _op_setitem(p):
    p["span"] = [9, 9]


def _op_setattr(p):
    p.span = [9, 9]


def _op_delitem(p):
    del p["span"]


def _op_pop(p):
    p.pop("span")


def _op_pop_default(p):
    p.pop("span", None)


def _op_popitem(p):
    p.popitem()                                          # "span" is the last inserted item


def _op_clear(p):
    p.clear()


def _op_update_mapping(p):
    p.update({"span": [9, 9]})


def _op_update_kwargs(p):
    p.update(span=[9, 9])


def _op_update_pairs(p):
    p.update([("span", [9, 9])])


def _op_ior(p):
    p |= {"span": [9, 9]}


FROZEN_OPS = [_op_setitem, _op_setattr, _op_delitem, _op_pop, _op_pop_default, _op_popitem,
              _op_clear, _op_update_mapping, _op_update_kwargs, _op_update_pairs, _op_ior]


@pytest.mark.parametrize("op", FROZEN_OPS, ids=lambda f: f.__name__[4:])
def test_every_rebind_or_removal_of_a_frozen_key_raises_value_error_naming_it(op):
    span = _ro([0, 1], np.int64)
    p = Props({"name": ["a", "b"], "span": span}, frozen=("span",))
    with pytest.raises(ValueError, match=re.escape("span")):
        op(p)
    assert p["span"] is span                             # still there, still the same array
    assert p.frozen == frozenset({"span"})


def _bulk_clear(p):
    p.clear()


def _bulk_update_mapping(p):
    p.update({"name": ["x", "y"], "new": [7, 7], "span": [9, 9], "after": [8, 8]})


def _bulk_update_pairs(p):
    p.update([("name", ["x", "y"]), ("new", [7, 7]), ("span", [9, 9]), ("after", [8, 8])])


def _bulk_update_kwargs(p):
    p.update(name=["x", "y"], new=[7, 7], span=[9, 9], after=[8, 8])


def _bulk_update_mapping_and_kwargs(p):
    p.update({"name": ["x", "y"], "new": [7, 7]}, span=[9, 9], after=[8, 8])


def _bulk_ior(p):
    p |= {"name": ["x", "y"], "new": [7, 7], "span": [9, 9], "after": [8, 8]}


BULK_OPS = [_bulk_clear, _bulk_update_mapping, _bulk_update_pairs, _bulk_update_kwargs,
            _bulk_update_mapping_and_kwargs, _bulk_ior]


@pytest.mark.parametrize("op", BULK_OPS, ids=lambda f: f.__name__[6:])
def test_a_refused_bulk_operation_changes_nothing(op):
    # free keys come before the frozen one, so a key-by-key implementation would
    # already have changed or added free keys when it reaches "span"
    p = Props({"name": ["a", "b"], "score": [1.0, 2.0], "span": [0, 1]}, frozen=("span",))
    before = dict(p)
    with pytest.raises(ValueError, match="span"):
        op(p)
    assert list(p) == list(before)
    for k, v in before.items():
        assert p[k] is v, k
    assert p.frozen == frozenset({"span"})


def test_popitem_pops_a_free_last_item_and_refuses_a_frozen_one():
    p = Props({"span": [0, 1], "name": ["a", "b"], "last": [2, 3]}, frozen=("span",))
    span, name, last = p["span"], p["name"], p["last"]
    k, v = p.popitem()
    assert k == "last" and v is last
    assert list(p) == ["span", "name"]
    k, v = p.popitem()
    assert k == "name" and v is name
    assert list(p) == ["span"] and p["span"] is span
    with pytest.raises(ValueError, match="span"):
        p.popitem()
    assert list(p) == ["span"] and p["span"] is span


@pytest.mark.parametrize("key", ["span", "name"])
def test_setdefault_on_an_existing_key_returns_it_and_stores_nothing(key):
    p = Props({"span": [0, 1], "name": ["a", "b"]}, frozen=("span",))
    before = dict(p)
    new = np.array([9, 9])
    assert p.setdefault(key, new) is before[key]
    assert list(p) == ["span", "name"]
    for k, v in before.items():
        assert p[k] is v, k


def test_setdefault_on_a_missing_key_stores_and_returns_the_read_only_array():
    p = Props({"span": [0, 1]}, frozen=("span",))
    a = np.array([3.0, 4.0], dtype=np.float32)
    got = p.setdefault("w", a)
    assert got is p["w"]
    assert got is not a and not np.shares_memory(got, a) and a.flags.writeable
    assert got.dtype == np.float32
    np.testing.assert_array_equal(got, [3.0, 4.0])
    _assert_read_only(got)
    ro = _ro([1, 2])
    assert p.setdefault("ro", ro) is ro and p["ro"] is ro


def test_free_keys_of_a_props_with_frozen_keys_stay_free():
    span = _ro([0, 1])
    p = Props({"span": span, "name": ["a", "b"]}, frozen=("span",))
    p["name"] = ["c", "d"]
    np.testing.assert_array_equal(p["name"], ["c", "d"])
    p.score = [1.0, 2.0]
    p.update({"extra": [0, 0]}, more=[1, 1])
    p |= {"last": [2, 2]}
    assert set(p) == {"span", "name", "score", "extra", "more", "last"}
    del p["name"]
    np.testing.assert_array_equal(p.pop("score"), [1.0, 2.0])
    assert set(p) == {"span", "extra", "more", "last"}
    assert p["span"] is span


def test_frozen_values_are_frozen_like_any_other():
    a = np.array([5, 6])
    p = Props({"span": a}, frozen=("span",))
    assert p["span"] is not a and a.flags.writeable
    _assert_read_only(p["span"])


# ---------------------------------------------------------------- pickling

@pytest.mark.parametrize("protocol", [pickle.DEFAULT_PROTOCOL, pickle.HIGHEST_PROTOCOL])
def test_pickles_with_its_frozen_keys_and_read_only_values(protocol):
    p = Props({"span": _ro([0, 3], np.int32), "w": np.array([0.5, 1.5], dtype=np.float32),
               "name": ["x", "y"]}, frozen=("span",))
    q = pickle.loads(pickle.dumps(p, protocol=protocol))
    assert type(q) is Props
    assert list(q) == ["span", "w", "name"]
    for k in p:
        assert q[k].dtype == p[k].dtype
        np.testing.assert_array_equal(q[k], p[k])
        assert not q[k].flags.writeable, k
    assert q.frozen == frozenset({"span"})
    with pytest.raises(ValueError, match="span"):
        q["span"] = [1, 1]
    assert q.w is q["w"]
    q["w"] = [9.0]                                       # free keys stay free
    np.testing.assert_array_equal(p["w"], [0.5, 1.5])
