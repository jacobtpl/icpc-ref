#include "../utilities/template.h"

namespace plain { // Lazy, Elm and Sub as shipped
#include "../../content/data-structures/PBBST.h"
}

// shift all keys, count and sum of keys
struct Lazy {
	ll add; // no initializer: the tree must value-initialise tags
	explicit operator bool() const { return add != 0; }
	Lazy& operator+=(const Lazy& o) { add += o.add; return *this; }
};
struct Elm {
	ll key; int id;
	void apply(const Lazy& z) { key += z.add; }
};
struct Sub {
	int s; ll sum;
	static Sub from_elm(const Elm& e) { return {1, e.key}; }
	friend Sub operator+(const Sub& l, const Sub& r) {
		return {l.s + r.s, l.sum + r.sum};
	}
	void apply(const Lazy& z) { sum += z.add * s; }
};
using T = plain::PBBST<Elm, Sub, Lazy>;
using P = plain::PBBST<plain::Elm, plain::Sub, plain::Lazy>;

ll addOf(const Lazy& z) { return z.add; }
ll addOf(const plain::Lazy&) { return 0; }
using Ref = vector<pair<ll, int>>; // (key, id) in tree order
// read-only (pending tags stay where they are): checks heights and
// balance; out = inorder (key, id), add = tags pending above n
template<class B> int check(typename B::Node n, Ref& out, ll add = 0) {
	if (!n) return 0;
	ll z = add + addOf(n->z);
	int a = check<B>(n->c[0], out, z);
	int id = -1;
	if constexpr (requires { n->n.id; }) id = n->n.id;
	out.emplace_back(n->n.key + add, id);
	int b = check<B>(n->c[1], out, z);
	assert(abs(a - b) <= 1 && n->h == 1 + max(a, b));
	return n->h;
}
template<class B> void same(typename B::Node t, const Ref& ref, bool ids) {
	Ref out; check<B>(t, out);
	assert(sz(out) == sz(ref));
	rep(i,0,sz(ref)) assert(out[i].first == ref[i].first && (!ids || out[i].second == ref[i].second));
}

// keys are unique
template<class B, class MK> void run(MK mk, bool rich) {
	using Node = typename B::Node; using K = typename B::K;
	rep(it,0,150) {
		B::reset();
		vector<pair<Node, Ref>> ver(1); // saved trees
		int range = it % 3 == 0 ? 4 : 30, nxt = 0;
		rep(vi,0,80) {
			auto [t, ref] = ver[rand() % sz(ver)];
			auto lb = [&](ll k) { return int(lower_bound(all(ref), mp(k, INT_MIN)) - ref.begin()); };
			auto ub = [&](ll k) { return int(lower_bound(all(ref), mp(k + 1, INT_MIN)) - ref.begin()); };
			auto at = [&](Node x, int i) {
				if (i == sz(ref)) return !x;
				return x && x->n.key == ref[i].first;
			};
			int ops = 1 + rand() % 3; // several without a step
			if (it % 10 == 0) ops = 20;
			rep(op,0,ops) {
				int k = rand() % 9; ll v = rand() % (range + 2) - 1;
				if (rich && !ref.empty()) v += ref[0].first;
				if (k < 2 && sz(ref) < 40) {
					t = B::insert(t, mk(v, nxt)); // no-op if v is there
					if (lb(v) == ub(v)) ref.insert(ref.begin() + lb(v), mp(v, nxt));
					nxt++;
				} else if (k < 4) {
					bool had = lb(v) < ub(v);
					if (k == 2) assert(!!B::find(t, K(v)) == had);
					bool thrown = 0;
					try { t = B::erase(t, K(v)); }
					catch (out_of_range&) { thrown = 1; } // t is intact
					assert(thrown == !had);
					if (had) ref.erase(ref.begin() + lb(v));
				} else if (k == 4) {
					assert(at(B::lower_bound(t, K(v)), lb(v)));
					assert(at(B::upper_bound(t, K(v)), ub(v)));
					Node f = B::find(t, K(v));
					assert(!!f == (lb(v) < ub(v)));
					if (f) assert(f->n.key == v);
				} else if (k < 7) {
					bool u = k == 6;
					auto [a, b] = u ? B::upper_bound_split(t, K(v)) : B::lower_bound_split(t, K(v));
					Ref ia, ib; check<B>(a, ia); check<B>(b, ib);
					assert(sz(ia) == (u ? ub(v) : lb(v)));
					assert(sz(ia) + sz(ib) == sz(ref));
					t = B::merge(a, b);
				} else if (k == 7) { // drop keys in [v, v + 3)
					auto [a, bc] = B::lower_bound_split(t, K(v));
					auto [b, c] = B::lower_bound_split(bc, K(v + 3));
					ref.erase(ref.begin() + lb(v), ref.begin() + lb(v + 3));
					t = B::merge(a, c);
				} else if (rich) {
					mk(t, v, ref); // lazy update
				}
				same<B>(t, ref, rich);
			}
			ver.emplace_back(t, ref);
			B::step();
			if (vi % 8 == 0 || vi == 79)
				for (auto& [r, want] : ver) same<B>(r, want, rich);
		}
		// queries on saved trees do not change them
		for (auto& [r, want] : ver) {
			ll v = rand() % (range + 2) - 1;
			if (!want.empty()) v += want[0].first;
			auto it2 = lower_bound(all(want), mp(v, INT_MIN));
			Node x = B::lower_bound(r, K(v));
			assert(!!x == (it2 != want.end()));
			if (x) assert(x->n.key == it2->first);
			same<B>(r, want, rich);
		}
	}
	B::reset();
}

struct MkRich {
	Elm operator()(ll v, int id) { return Elm{v, id}; }
	// shift every key >= v by a constant, check count and sum
	void operator()(T::Node& t, ll v, Ref& ref) {
		auto [a, b] = T::lower_bound_split(t, v);
		ll d = rand() % 5, sum = 0; int cnt = 0;
		for (auto& [key, id] : ref) if (key >= v) key += d, cnt++, sum += key;
		if (b) {
			b = T::clone(b), b->apply(Lazy{d});
			assert(b->s.s == cnt && b->s.sum == sum);
		} else assert(cnt == 0);
		t = T::merge(a, b);
	}
};
struct MkPlain {
	plain::Elm operator()(ll v, int) { return plain::Elm{(int)v}; }
	void operator()(P::Node&, ll, Ref&) {}
};

int main() {
	srand(11);
	run<T>(MkRich(), 1);
	run<P>(MkPlain(), 0);
	// a second insert of a key keeps the first element
	T::Node t;
	rep(i,0,1000) t = T::insert(t, Elm{i % 10, i});
	Ref out; check<T>(t, out);
	assert(sz(out) == 10 && sz(T::N) == 10);
	rep(i,0,10) assert(out[i] == mp(ll(i), i));
	// sorted inserts keep the tree balanced; an operation on a
	// saved tree makes O(log N) nodes, a query none
	P::Node p;
	rep(i,0,200000) p = P::insert(p, plain::Elm{i});
	assert(p->h <= 19 && sz(P::N) == 200000);
	rep(i,0,1000) {
		P::step();
		int before = sz(P::N); int key = rand() % 200000;
		assert(P::find(p, key)->n.key == key && !P::find(p, -1));
		assert(sz(P::N) == before);
		// a key that lives in a node may be passed: copies move N
		P::Node q = P::erase(p, P::find(p, key)->n.key);
		assert(sz(P::N) - before <= 6 * 19 && !P::find(q, key));
		before = sz(P::N);
		q = P::insert(q, plain::Elm{key});
		assert(sz(P::N) - before <= 3 * 19 && P::find(q, key));
		assert(P::find(p, key));
	}
	// T's keys too, with a tag pending; shrink_to_fit makes the
	// next copy move N
	T::reset(); t = {};
	rep(i,0,300) t = T::insert(t, Elm{i, i});
	rep(i,0,300) {
		T::step();
		T::Node u = T::clone(t); u->apply(Lazy{1}); // keys i + 1
		ll k = rand() % 300;
		auto key = [&]() -> const ll& {
			T::N.shrink_to_fit();
			return T::find(t, k)->n.key; // t has no tags: no copy
		};
		T::Node x = T::upper_bound(u, key());
		assert(x ? x->n.key == k + 1 : k == 299);
		auto [a, b] = i % 2 ? T::lower_bound_split(u, key()) : T::upper_bound_split(u, key());
		assert((a ? a->s.s : 0) == (i % 2 ? k - 1 : k));
		u = T::merge(a, b);
		assert(u->s.s == 300);
		u = T::clone(t), u->apply(Lazy{1});
		if (k) u = T::erase(u, key()), assert(u->s.s == 299);
		assert(t->s.s == 300);
	}
	cout << "Tests passed!" << endl;
}
