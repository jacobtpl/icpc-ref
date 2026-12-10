#include "../utilities/template.h"

namespace plain { // Lazy, Elm and Sub as shipped
#include "../../content/data-structures/BBST.h"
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
using T = plain::BBST<Elm, Sub, Lazy>;
using P = plain::BBST<plain::Elm, plain::Sub, plain::Lazy>;

ll addOf(const Lazy& z) { return z.add; }
ll addOf(const plain::Lazy&) { return 0; }
// read-only (pending tags stay where they are): checks heights and
// balance; keys = inorder keys, add = tags pending above n
template<class B> int check(typename B::Node n, vector<ll>& keys, vi* ids = 0, ll add = 0) {
	if (!n) return 0;
	ll z = add + addOf(n->z);
	int a = check<B>(n->c[0], keys, ids, z);
	keys.push_back(n->n.key + add);
	if (ids) ids->push_back(n.i);
	int b = check<B>(n->c[1], keys, ids, z);
	assert(abs(a - b) <= 1 && n->h == 1 + max(a, b));
	return n->h;
}

// ref holds (key, id) in tree order; keys are unique
template<class B, class MK> void run(MK mk, bool rich) {
	using Node = typename B::Node; using K = typename B::K;
	rep(it,0,300) {
		Node t; vector<pair<ll, int>> ref;
		int range = it % 3 == 0 ? 4 : 30, nxt = 0;
		auto lb = [&](ll k) { return int(lower_bound(all(ref), mp(k, INT_MIN)) - ref.begin()); };
		auto ub = [&](ll k) { return int(lower_bound(all(ref), mp(k + 1, INT_MIN)) - ref.begin()); };
		auto same = [&](Node x, int i) {
			if (i == sz(ref)) return !x;
			return x && x->n.key == ref[i].first;
		};
		rep(op,0,400) {
			int k = rand() % 9; ll v = rand() % (range + 2) - 1;
			if (rich && !ref.empty()) v += ref[0].first;
			if (k < 2 && sz(ref) < 60) {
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
				assert(same(B::lower_bound(t, K(v)), lb(v)));
				assert(same(B::upper_bound(t, K(v)), ub(v)));
				Node f = B::find(t, K(v));
				assert(!!f == (lb(v) < ub(v)));
				if (f) assert(f->n.key == v);
			} else if (k < 7) {
				bool u = k == 6;
				auto [a, b] = u ? B::upper_bound_split(t, K(v)) : B::lower_bound_split(t, K(v));
				vector<ll> ia, ib; check<B>(a, ia); check<B>(b, ib);
				assert(sz(ia) == (u ? ub(v) : lb(v)));
				assert(sz(ia) + sz(ib) == sz(ref));
				t = B::merge(a, b);
			} else if (k == 7) { // drop keys in [v, v + 3)
				auto [a, bc] = B::lower_bound_split(t, K(v));
				auto [b, c] = B::lower_bound_split(bc, K(v + 3));
				B::clear(b);
				ref.erase(ref.begin() + lb(v), ref.begin() + lb(v + 3));
				t = B::merge(a, c);
			} else if (rich) {
				mk(t, v, ref); // lazy update
			}
			vector<ll> keys; check<B>(t, keys);
			assert(sz(keys) == sz(ref));
			rep(i,0,sz(ref)) assert(keys[i] == ref[i].first);
			if constexpr (requires (Node x) { x->n.id; }) {
				vi ids; keys.clear(); check<B>(t, keys, &ids);
				rep(i,0,sz(ref)) assert(B::N[ids[i]].n.id == ref[i].second);
			}
			assert(sz(B::bank) + sz(ref) == sz(B::N)); // no leaks
		}
		B::clear(t);
		assert(sz(B::bank) == sz(B::N));
	}
}

struct MkRich {
	Elm operator()(ll v, int id) { return Elm{v, id}; }
	// shift every key >= v by a constant, check count and sum
	void operator()(T::Node& t, ll v, vector<pair<ll, int>>& ref) {
		auto [a, b] = T::lower_bound_split(t, v);
		ll d = rand() % 5, sum = 0; int cnt = 0;
		for (auto& [key, id] : ref) if (key >= v) key += d, cnt++, sum += key;
		if (b) {
			b->apply(Lazy{d});
			assert(b->s.s == cnt && b->s.sum == sum);
		} else assert(cnt == 0);
		t = T::merge(a, b);
	}
};
struct MkPlain {
	plain::Elm operator()(ll v, int) { return plain::Elm{(int)v}; }
	void operator()(P::Node&, ll, vector<pair<ll, int>>&) {}
};

int main() {
	srand(11);
	run<T>(MkRich(), 1);
	run<P>(MkPlain(), 0);
	// a second insert of a key keeps the first element
	T::Node t;
	rep(i,0,1000) t = T::insert(t, Elm{i % 10, i});
	vector<ll> keys; vi ids; check<T>(t, keys, &ids);
	assert(sz(keys) == 10 && sz(T::N) - sz(T::bank) == 10);
	rep(i,0,10) assert(keys[i] == i && T::N[ids[i]].n.id == i);
	// sorted inserts keep the tree balanced
	P::Node p;
	rep(i,0,200000) p = P::insert(p, plain::Elm{i});
	assert(p->h <= 19);
	cout << "Tests passed!" << endl;
}
