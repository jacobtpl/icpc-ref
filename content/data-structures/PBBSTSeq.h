/**
 * Author: Siyong
 * Date: 2026-12-10
 * License: CC0
 * Source: me
 * Description: Persistent AVL tree as a sequence, by
 *  0-indexed position: BBSTSeq.h on top of PBBST.h, read
 *  both. Sub must keep the size s. split, insert_at and
 *  erase_at behave as in BBSTSeq.h (they throw if k is out
 *  of range), but trees saved by step() stay valid.
 * Usage: using T = PBBSTSeq<Elm, Sub, Lazy>;
 *  T::Node a; a = T::insert_at(a, 0, Elm{});
 *  T::step(); // a is now a saved version
 *  T::Node b = T::insert_at(a, 1, Elm{}); // a intact
 *  auto [l, r] = T::split(a, 1); // a intact
 * Time: O(log N) time and new nodes per operation
 * Status: stress-tested
 */
#pragma once

#include "PBBST.h"

struct Lazy {
	explicit operator bool() const { return 0; }
	Lazy& operator+=(const Lazy&) { return *this; }
};
struct Elm {
	void apply(const Lazy&) {}
};
struct Sub {
	int s;
	static Sub from_elm(const Elm&) { return {1}; }
	friend Sub operator+(const Sub& l, const Sub& r) {
		return {l.s + r.s};
	}
	void apply(const Lazy&) {}
};

template<class Elm, class Sub, class Lazy>
struct PBBSTSeq : PBBST<Elm, Sub, Lazy> {
	using B = PBBST<Elm, Sub, Lazy>; using typename B::Node;
	using B::up, B::down, B::bal;
	using B::merge, B::merge_root, B::make_node;
	static int gs(Node n) { return n ? n->s.s : 0; }
	static pair<Node, Node> split(Node n, int k) {
		if (k < 0 || k > gs(n)) throw out_of_range("k");
		if (!n) return {};
		n = down(n);
		int ls = gs(n->c[0]);
		if (k <= ls) {
			auto [l, r] = split(n->c[0], k);
			return {l, merge_root(r, n, n->c[1])};
		}
		auto [l, r] = split(n->c[1], k - ls - 1);
		return {merge_root(n->c[0], n, l), r};
	}
	static Node insert_at(Node n, int k, Elm e) {
		if (k < 0 || k > gs(n)) throw out_of_range("k");
		if (!n) return make_node(e);
		n = down(n);
		int ls = gs(n->c[0]); bool d = k > ls;
		Node x = insert_at(n->c[d], d ? k - ls - 1 : k, e);
		return n->c[d] = x, up(n), bal(n); // insert_at moves N
	}
	static Node erase_at(Node n, int k) {
		if (k < 0 || k >= gs(n)) throw out_of_range("k");
		n = down(n);
		int ls = gs(n->c[0]); bool d = k > ls;
		if (k == ls) return merge(n->c[0], n->c[1]);
		Node x = erase_at(n->c[d], d ? k - ls - 1 : k);
		return n->c[d] = x, up(n), bal(n);
	}
};
