/**
 * Author: Siyong
 * Date: 2026-12-10
 * License: CC0
 * Source: me
 * Description: AVL tree, as a sequence (seq ops) and as
 *  an ordered set like std::set (ord ops); delete the part
 *  not needed. Write three structs for the problem:
 *  Lazy, a pending update: operator bool (is one pending)
 *  and += (compose, the argument is applied second).
 *  Elm, one element: apply(Lazy). Ord ops need key.
 *  Sub, info on a subtree: from_elm(Elm), + (left operand
 *  is to the left) and apply(Lazy). Seq ops need size s.
 *  A Node is an index, empty if false. n->n is its Elm,
 *  n->s the Sub of its subtree, n->apply(z) updates the
 *  whole subtree. Trees are their roots: every function
 *  consumes the roots it is given and returns the new ones.
 *  merge_root(l, n, r) joins l, the single node n and r.
 *  clear(n) frees a tree for reuse by make_node.
 *  Seq: split(n, k) gives the first k elements and the
 *  rest, insert_at(n, k, e) makes e the k-th element,
 *  erase_at(n, k) removes the k-th. They throw if k is out
 *  of range (split and insert_at allow k = size) and leave
 *  the tree as it was. Range update or query: split twice,
 *  use the root of the middle (m->apply(z), m->s), merge.
 *  Ord: insert does nothing if the key is there (the old
 *  element stays), erase throws if it is not and leaves
 *  the tree as it was. lower_bound / upper_bound give the
 *  first node with key >= k / key > k, find a node with
 *  key k (empty Node if none). lower_bound_split gives
 *  (keys < k, keys >= k), upper_bound_split gives
 *  (keys <= k, keys > k).
 * Usage: using T = BBST<Elm, Sub, Lazy>;
 *  T::Node r; r = T::insert_at(r, 0, Elm{});
 *  auto [a, b] = T::split(r, 1); r = T::merge(a, b);
 *  T::Node q; q = T::insert(q, Elm{5});
 *  if (T::Node x = T::find(q, 5)) q = T::erase(q, 5);
 * Time: O(log N) per operation, clear is O(N)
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

template<class Elm, class Sub, class Lazy> struct BBST {
	// ---- shared ops ----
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
	// ---- seq ops: by 0-indexed position, need Sub::s ----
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
	// ---- ord ops: by key, need Elm::key with < ----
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
	static PN split_bound(Node n, const K& k, bool ub) {
		if (!n) return {};
		down(n);
		if (rt(n, k, ub)) {
			auto [l, r] = split_bound(n->c[0], k, ub);
			return {l, merge_root(r, n, n->c[1])};
		}
		auto [l, r] = split_bound(n->c[1], k, ub);
		return {merge_root(n->c[0], n, l), r};
	}
	static PN lower_bound_split(Node n, const K& k) {
		return split_bound(n, k, 0); }
	static PN upper_bound_split(Node n, const K& k) {
		return split_bound(n, k, 1); }
};
