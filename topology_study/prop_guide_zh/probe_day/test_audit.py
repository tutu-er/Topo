"""Regression checks on deliberately wrong links, not numerical experiments."""

from unittest import TestCase, main

from audit import verify
from build import flatten, scenario, sources
from chapters import chapters


class BindingTests(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = sources()

    def setUp(self):
        self.diagram, self.book, _ = scenario(self.src)
        self.nodes = {m["key"]: m for m in flatten(self.diagram["steps"])}

    def assert_invalid(self):
        with self.assertRaises(ValueError):
            verify(self.src, self.diagram, self.book)

    def test_release(self):
        stats = verify(self.src, self.diagram, self.book)
        self.assertEqual(
            (stats["calls"], stats["messages"], stats["bookmarks"], stats["anchors"]), (26, 86, 27, 147)
        )

    def test_guide_and_stale_line(self):
        reading = chapters(self.src)
        self.assertEqual([len(x) for x in reading.values()], [6, 7, 7])
        src = dict(self.src)
        src["alg2.py"] = [""] + src["alg2.py"]
        with self.assertRaisesRegex(ValueError, "alg2.py:217"):
            chapters(src)

    def test_weight_is_not_feedback(self):
        self.nodes["weight"]["callLocation"] = self.nodes["predict"]["callLocation"]
        self.assert_invalid()

    def test_same_line_two_calls(self):
        self.nodes["join"]["defLocation"] = self.nodes["hours"]["defLocation"]
        self.assert_invalid()

    def test_wrong_method(self):
        self.nodes["deliver"]["defLocation"] = self.nodes["menu"]["defLocation"]
        self.assert_invalid()

    def test_ambiguous_names(self):
        for key, line in [("deliver", 617), ("menu", 587), ("commit", 607)]:
            with self.subTest(key=key):
                node = self.nodes[key]["defLocation"]
                saved = node.copy()
                node.update(line=line, expectedLineText=self.src[node["filePath"]][line - 1])
                self.assert_invalid()
                node.update(saved)

    def test_stale_bookmark(self):
        self.book["items"][0]["expectedLineText"] = "pass"
        self.assert_invalid()

    def test_branches(self):
        hour = next(m for m in self.diagram["steps"] if m["key"] == "hour")["branches"][0]["steps"]
        choice = next(m for m in hour if m["key"] == "eligible")["branches"][0]["steps"]
        buy = next(m for m in choice if m["key"] == "buy")["branches"][0]["steps"]
        for key in ["deliver", "hours", "join"]:
            with self.subTest(key=key):
                i = hour.index(self.nodes[key])
                buy.append(hour.pop(i))
                self.assert_invalid()
                hour.insert(i, buy.pop())

    def test_solver_exits(self):
        self.nodes["no_menu"]["callLocation"] = self.nodes["solve_ret"]["callLocation"]
        self.assert_invalid()


if __name__ == "__main__":
    main()
