/**
 * Author: Siyong
 * Date: 2026-12-10
 * License: CC0
 * Source: me
 * Description: AVL tree as an ordered set, like std::set.
 *  Elm must have a member key, compared with <; add fields
 *  to Lazy, Elm and Sub for the problem (see BBST.h).
 *  insert does nothing if the key is already there (the
 *  old element stays), erase throws if the key is not
 *  there and leaves the tree as it was; both return the
 *  new root.
 *  lower_bound / upper_bound give the first node with
 *  key >= k / key > k, find a node with key k (empty Node
 *  if none). lower_bound_split gives (keys < k, keys >= k),
 *  upper_bound_split gives (keys <= k, keys > k).
 * Usage: using T = BBSTOrd<Elm, Sub, Lazy>;
 *  T::Node r; r = T::insert(r, Elm{5});
 *  if (T::Node x = T::find(r, 5)) r = T::erase(r, x->n.key);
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
	ll key;
	void apply(const Lazy&) {}
};
struct Sub {
	static Sub from_elm(const Elm&) { return {}; }
	friend Sub operator+(const Sub&, const Sub&) { return {}; }
	void apply(const Lazy&) {}
};

template<class Elm, class Sub, class Lazy>
struct BBSTOrd : BBST<Elm, Sub, Lazy> {
	using B = BBST<Elm, Sub, Lazy>; using typename B::Node;
	using B::up, B::down, B::bal, B::bank;
	using B::merge, B::merge_root, B::make_node;
	using K = decltype(Elm::key);
	// is n right of the bound: key >= k, or key > k if ub
	static bool rt(Node n, const K& k, bool ub) {
		return ub ? k < n->n.key : !(n->n.key < k);
	}
	static Node insert(Node n, Elm e) {
		if (!n) return make_node(e);
		down(n);
		bool d = n->n.key < e.key;
		if (!d && !(e.key < n->n.key)) return n;
		Node x = insert(n->c[d], e);
		return n->c[d] = x, up(n), bal(n); // make_node moves N
	}
	static Node erase(Node n, const K& k) {
		if (!n) throw out_of_range("no such key");
		down(n);
		bool d = n->n.key < k;
		if (!d && !(k < n->n.key))
			return bank.push_back(n), merge(n->c[0], n->c[1]);
		n->c[d] = erase(n->c[d], k);
		return up(n), bal(n);
	}
	static Node bound(Node n, const K& k, bool ub) {
		Node r;
		while (n) {
			down(n);
			if (rt(n, k, ub)) r = n, n = n->c[0];
			else n = n->c[1];
		}
		return r;
	}
	static Node lower_bound(Node n, const K& k) {
		return bound(n, k, 0); }
	static Node upper_bound(Node n, const K& k) {
		return bound(n, k, 1); }
	static Node find(Node n, const K& k) {
		Node r = bound(n, k, 0);
		return r && !(k < r->n.key) ? r : Node{};
	}
	using PN = pair<Node, Node>;
	static PN split(Node n, const K& k, bool ub) {
		if (!n) return {};
		down(n);
		if (rt(n, k, ub)) {
			auto [l, r] = split(n->c[0], k, ub);
			return {l, merge_root(r, n, n->c[1])};
		}
		auto [l, r] = split(n->c[1], k, ub);
		return {merge_root(n->c[0], n, l), r};
	}
	static PN lower_bound_split(Node n, const K& k) {
		return split(n, k, 0); }
	static PN upper_bound_split(Node n, const K& k) {
		return split(n, k, 1); }
};
