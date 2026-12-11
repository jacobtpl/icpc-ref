/**
 * Author: Siyong
 * Date: 2026-12-10
 * License: CC0
 * Source: me
 * Description: Persistent AVL tree with the API of BBST.h,
 *  read that first: same Lazy, Elm and Sub, same seq ops
 *  and ord ops with the same behavior.
 *  Versions work as in PersistentSegmentTree.h: nodes made
 *  since the last step() are changed in place, older ones
 *  are copied first. So every tree that existed at a step()
 *  stays valid forever, and functions only consume the
 *  roots they are given that were made after it.
 *  To update or change a root by hand: n = clone(n), then
 *  n->apply(z). Nodes given by find and the bounds are for
 *  reading only, and may be copies. Nodes are never freed:
 *  call reset() between testcases.
 * Usage: using T = PBBST<Elm, Sub, Lazy>;
 *  T::Node a; a = T::insert_at(a, 0, Elm{});
 *  T::step(); // a is now a saved version
 *  T::Node b = T::insert_at(a, 1, Elm{}); // a intact
 *  auto [l, r] = T::split(a, 1); // a intact
 * Time: O(log N) time and new nodes per operation
 * Status: stress-tested
 */
#pragma once

struct Lazy {
	explicit operator bool() const { return 0; }
	Lazy& operator+=(const Lazy&) { return *this; }
};
struct Elm {
	int key; // for the ord ops
	void apply(const Lazy&) {}
};
struct Sub {
	int s; // size, for the seq ops
	static Sub from_elm(const Elm&) { return {1}; }
	friend Sub operator+(const Sub& l, const Sub& r) {
		return {l.s + r.s};
	}
	void apply(const Lazy&) {}
};

template<class Elm, class Sub, class Lazy> struct PBBST {
	// ---- shared ops ----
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
	// ---- seq ops: by 0-indexed position, need Sub::s ----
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
	// ---- ord ops: by key, need Elm::key with < ----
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
	static PN split_bound(Node n, K k, bool ub) {
		if (!n) return {};
		n = down(n);
		if (rt(n, k, ub)) {
			auto [l, r] = split_bound(n->c[0], k, ub);
			return {l, merge_root(r, n, n->c[1])};
		}
		auto [l, r] = split_bound(n->c[1], k, ub);
		return {merge_root(n->c[0], n, l), r};
	}
	static PN lower_bound_split(Node n, K k) {
		return split_bound(n, k, 0); }
	static PN upper_bound_split(Node n, K k) {
		return split_bound(n, k, 1); }
};
