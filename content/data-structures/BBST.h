/**
 * Author: Siyong
 * Date: 2026-12-10
 * License: CC0
 * Source: me
 * Description: AVL tree core shared by BBSTSeq.h (split,
 *  insert_at, erase_at by position) and BBSTOrd.h (insert,
 *  erase, bounds by key). Their functions can be pasted
 *  into this struct as they are, both sets at once too.
 *  Write three structs for the problem:
 *  Lazy, a pending update: operator bool (is one pending)
 *  and += (compose, the argument is applied second).
 *  Elm, one element: apply(Lazy).
 *  Sub, info on a subtree: from_elm(Elm), + (left operand
 *  is to the left) and apply(Lazy).
 *  A Node is an index, empty if false. n->n is its Elm,
 *  n->s the Sub of its subtree, n->apply(z) updates the
 *  whole subtree. Trees are their roots: every function
 *  consumes the roots it is given and returns the new ones.
 *  merge_root(l, n, r) joins l, the single node n and r.
 *  clear(n) frees a tree for reuse by make_node.
 * Time: O(log N) per operation, clear is O(N)
 * Status: stress-tested through BBSTSeq.h and BBSTOrd.h
 */
#pragma once

template<class Elm, class Sub, class Lazy> struct BBST {
	struct NodeInfo;
	struct Node {
		int i = -1;
		explicit operator bool() const { return i != -1; }
		NodeInfo* operator->() const { return &N[i]; }
	};
	struct NodeInfo {
		Elm n; Sub s; Lazy z{}; array<Node, 2> c; int h = 1;
		NodeInfo(Elm e) : n(e), s(Sub::from_elm(n)) {}
		void apply(const Lazy& o) {
			n.apply(o), s.apply(o), z += o; }
	};
	static inline vector<NodeInfo> N;
	static inline vector<Node> bank;
	static int gh(Node n) { return n ? n->h : 0; }
	static void up(Node n) {
		assert(!n->z); // down(n) must come first
		Node l = n->c[0], r = n->c[1];
		n->h = 1 + max(gh(l), gh(r));
		n->s = Sub::from_elm(n->n);
		if (l) n->s = l->s + n->s;
		if (r) n->s = n->s + r->s;
	}
	static void down(Node n) {
		if (!n->z) return;
		for (Node x : n->c) if (x) x->apply(n->z);
		n->z = Lazy{};
	}
	static Node rot(Node n, bool d) {
		Node o = n->c[d]; down(n), down(o);
		n->c[d] = exchange(o->c[!d], n);
		return up(n), up(o), o;
	}
	static Node bal(Node n) { // after up(n), heights differ <= 2
		int b = gh(n->c[1]) - gh(n->c[0]);
		if (abs(b) < 2) return n;
		bool d = b > 0; Node o = n->c[d];
		if (gh(o->c[d]) + 1 != o->h) n->c[d] = rot(o, !d);
		return rot(n, d);
	}
	static Node merge_root(Node l, Node n, Node r) {
		if (gh(l) > gh(r) + 1) return down(l),
			l->c[1] = merge_root(l->c[1], n, r), up(l), bal(l);
		if (gh(r) > gh(l) + 1) return down(r),
			r->c[0] = merge_root(l, n, r->c[0]), up(r), bal(r);
		return down(n), n->c = {l, r}, up(n), n;
	}
	static Node merge(Node l, Node r) {
		if (!l || !r) return l ? l : r;
		if (gh(l) < gh(r)) return down(r),
			r->c[0] = merge(l, r->c[0]), up(r), bal(r);
		return down(l), l->c[1] = merge(l->c[1], r), up(l), bal(l);
	}
	static Node make_node(Elm e) {
		if (bank.empty())
			return N.emplace_back(e), Node{sz(N) - 1};
		Node n = bank.back(); bank.pop_back();
		return N[n.i] = NodeInfo(e), n;
	}
	static void clear(Node n) {
		if (!n) return;
		for (Node x : n->c) clear(x);
		bank.push_back(n);
	}
};
