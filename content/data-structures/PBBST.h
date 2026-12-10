/**
 * Author: Siyong
 * Date: 2026-12-10
 * License: CC0
 * Source: me
 * Description: Persistent AVL tree core shared by
 *  PBBSTSeq.h and PBBSTOrd.h, with the API of BBST.h: write
 *  Lazy, Elm and Sub as described there. Their functions
 *  can be pasted into this struct as they are, both sets
 *  at once too.
 *  Versions work as in PersistentSegmentTree.h: nodes made
 *  since the last step() are changed in place, older ones
 *  are copied first. So every tree that existed at a step()
 *  stays valid forever, and functions only consume the
 *  roots they are given that were made after it.
 *  To update or change a root by hand: n = clone(n), then
 *  n->apply(z). Nodes are never freed: call reset()
 *  between testcases.
 * Time: O(log N) time and new nodes per operation
 * Status: stress-tested through PBBSTSeq.h and PBBSTOrd.h
 */
#pragma once

template<class Elm, class Sub, class Lazy> struct PBBST {
	struct NodeInfo;
	struct Node {
		int i = -1;
		explicit operator bool() const { return i != -1; }
		NodeInfo* operator->() const { return &N[i]; }
	};
	struct NodeInfo {
		Elm n; Sub s; Lazy z{}; array<Node, 2> c;
		int h = 1, t = T;
		NodeInfo(Elm e) : n(e), s(Sub::from_elm(n)) {}
		void apply(const Lazy& o) {
			assert(t == T); // clone first
			n.apply(o), s.apply(o), z += o; }
	};
	static inline vector<NodeInfo> N;
	static inline int T;
	static void step() { T++; }
	static void reset() { N.clear(), T = 0; }
	static Node clone(Node n) { // copy that may be changed
		if (!n || n->t == T) return n;
		return N.push_back(N[n.i]), N.back().t = T, Node{sz(N)-1};
	}
	static int gh(Node n) { return n ? n->h : 0; }
	static void up(Node n) {
		assert(n->t == T && !n->z); // n = down(n) comes first
		Node l = n->c[0], r = n->c[1];
		n->h = 1 + max(gh(l), gh(r));
		n->s = Sub::from_elm(n->n);
		if (l) n->s = l->s + n->s;
		if (r) n->s = n->s + r->s;
	}
	static Node down(Node n) { // clone of n without a tag
		n = clone(n);
		if (!n->z) return n;
		rep(d,0,2) if (n->c[d]) {
			Node x = clone(n->c[d]); // moves N
			n->c[d] = x, x->apply(n->z);
		}
		return n->z = Lazy{}, n;
	}
	static Node rot(Node n, bool d) {
		n = down(n); Node o = down(n->c[d]);
		n->c[d] = exchange(o->c[!d], n);
		return up(n), up(o), o;
	}
	static Node bal(Node n) { // after up(n), heights differ <= 2
		int b = gh(n->c[1]) - gh(n->c[0]);
		if (abs(b) < 2) return n;
		bool d = b > 0; Node o = n->c[d];
		if (gh(o->c[d]) + 1 != o->h) o = rot(o, !d), n->c[d] = o;
		return rot(n, d);
	}
	static Node merge_root(Node l, Node n, Node r) {
		if (gh(l) > gh(r) + 1) {
			l = down(l); Node x = merge_root(l->c[1], n, r);
			return l->c[1] = x, up(l), bal(l);
		}
		if (gh(r) > gh(l) + 1) {
			r = down(r); Node x = merge_root(l, n, r->c[0]);
			return r->c[0] = x, up(r), bal(r);
		}
		return n = down(n), n->c = {l, r}, up(n), n;
	}
	static Node merge(Node l, Node r) {
		if (!l || !r) return l ? l : r;
		bool d = gh(l) < gh(r);
		Node n = down(d ? r : l), x = d ? merge(l, n->c[0])
			: merge(n->c[1], r);
		return n->c[!d] = x, up(n), bal(n);
	}
	static Node make_node(Elm e) {
		return N.emplace_back(e), Node{sz(N) - 1};
	}
};
