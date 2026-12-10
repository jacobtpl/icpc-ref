/**
 * Author: Siyong
 * Date: 2026-12-10
 * License: CC0
 * Source: me
 * Description: Persistent AVL tree as an ordered set:
 *  BBSTOrd.h on top of PBBST.h, read both. Elm must have a
 *  member key, compared with <. All functions behave as in
 *  BBSTOrd.h (insert skips a key that is there, erase
 *  throws if it is not), but trees saved by step() stay
 *  valid. Nodes given by find and the bounds are for
 *  reading only, and may be copies.
 * Usage: using T = PBBSTOrd<Elm, Sub, Lazy>;
 *  T::Node a; a = T::insert(a, Elm{5});
 *  T::step(); // a is now a saved version
 *  T::Node b = T::erase(a, 5); // a intact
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
	ll key;
	void apply(const Lazy&) {}
};
struct Sub {
	static Sub from_elm(const Elm&) { return {}; }
	friend Sub operator+(const Sub&, const Sub&) { return {}; }
	void apply(const Lazy&) {}
};

template<class Elm, class Sub, class Lazy>
struct PBBSTOrd : PBBST<Elm, Sub, Lazy> {
	using B = PBBST<Elm, Sub, Lazy>; using typename B::Node;
	using B::up, B::down, B::bal;
	using B::merge, B::merge_root, B::make_node;
	using K = decltype(Elm::key);
	// is n right of the bound: key >= k, or key > k if ub
	static bool rt(Node n, const K& k, bool ub) {
		return ub ? k < n->n.key : !(n->n.key < k);
	}
	static Node insert(Node n, Elm e) {
		if (!n) return make_node(e);
		n = down(n);
		bool d = n->n.key < e.key;
		if (!d && !(e.key < n->n.key)) return n;
		Node x = insert(n->c[d], e);
		return n->c[d] = x, up(n), bal(n); // insert moves N
	}
	// keys by value: k may be in a node, and copies move N
	static Node erase(Node n, K k) {
		if (!n) throw out_of_range("no such key");
		n = down(n);
		bool d = n->n.key < k;
		if (!d && !(k < n->n.key)) return merge(n->c[0], n->c[1]);
		Node x = erase(n->c[d], k);
		return n->c[d] = x, up(n), bal(n);
	}
	static Node bound(Node n, K k, bool ub) {
		Node r;
		while (n) {
			if (n->z) n = down(n); // a copy outside the tree
			if (rt(n, k, ub)) r = n, n = n->c[0];
			else n = n->c[1];
		}
		return r;
	}
	static Node lower_bound(Node n, K k) {
		return bound(n, k, 0); }
	static Node upper_bound(Node n, K k) {
		return bound(n, k, 1); }
	static Node find(Node n, K k) {
		Node r = bound(n, k, 0);
		return r && !(k < r->n.key) ? r : Node{};
	}
	using PN = pair<Node, Node>;
	static PN split(Node n, K k, bool ub) {
		if (!n) return {};
		n = down(n);
		if (rt(n, k, ub)) {
			auto [l, r] = split(n->c[0], k, ub);
			return {l, merge_root(r, n, n->c[1])};
		}
		auto [l, r] = split(n->c[1], k, ub);
		return {merge_root(n->c[0], n, l), r};
	}
	static PN lower_bound_split(Node n, K k) {
		return split(n, k, 0); }
	static PN upper_bound_split(Node n, K k) {
		return split(n, k, 1); }
};
