from ir import InvertedRepeat


def test_inverted_repeat_maps_coordinates_between_copies() -> None:
    repeat = InvertedRepeat(10, 20, 100, 110)

    assert repeat.length == 11
    assert repeat.contains_first(12, 18)
    assert repeat.contains_second(102, 108)
    assert repeat.map_coordinate(12, from_first=True) == 102
    assert repeat.map_coordinate(108, from_first=False) == 18
    assert repeat.map_interval(12, 18, from_first=True) == (102, 108)
    assert repeat.map_interval(102, 108, from_first=False) == (12, 18)
