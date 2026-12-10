/**
 * Author: Siyong
 * Date: 2026-12-10
 * License: CC0
 * Source: me
 * Description: AVL tree as a sequence, by 0-indexed
 *  position. Sub must keep the size s; add fields to Lazy,
 *  Elm and Sub for the problem (see BBST.h).
 *  split(n, k) gives the first k elements and the rest.
 *  insert_at(n, k, e) makes e the k-th element,
 *  erase_at(n, k) removes the k-th; both return the new
 *  root.
 *  They throw if k is out of range (split and insert_at
 *  allow k = size) and leave the tree as it was.
 *  Range update or query: split twice, use the root of the
 *  middle part (m->apply(z) or m->s), merge back.
 * Usage: using T = BBSTSeq<Elm, Sub, Lazy>;
 *  T::Node r; r = T::insert_at(r, 0, Elm{});
 *  auto [a, b] = T::split(r, 1); r = T::merge(a, b);
 * Time: O(log N) per operation
 * Status: stress-tested
 */
#pragma once

#include "BBST.h"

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
struct BBSTSeq : BBST<Elm, Sub, Lazy> {
	using B = BBST<Elm, Sub, Lazy>; using typename B::Node;
	using B::up, B::down, B::bal, B::bank;
	using B::merge, B::merge_root, B::make_node;
	static int gs(Node n) { return n ? n->s.s : 0; }
	static pair<Node, Node> split(Node n, int k) {
		if (k < 0 || k > gs(n)) throw out_of_range("k");
		if (!n) return {};
		down(n);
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
		down(n);
		int ls = gs(n->c[0]); bool d = k > ls;
		Node x = insert_at(n->c[d], d ? k - ls - 1 : k, e);
		return n->c[d] = x, up(n), bal(n); // make_node moves N
	}
	static Node erase_at(Node n, int k) {
		if (k < 0 || k >= gs(n)) throw out_of_range("k");
		down(n);
		int ls = gs(n->c[0]); bool d = k > ls;
		if (k == ls)
			return bank.push_back(n), merge(n->c[0], n->c[1]);
		n->c[d] = erase_at(n->c[d], d ? k - ls - 1 : k);
		return up(n), bal(n);
	}
};
