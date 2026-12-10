#include "../utilities/template.h"

#include "../../content/data-structures/BBST.h"
namespace plain { // Lazy, Elm and Sub as shipped
#include "../../content/data-structures/BBSTSeq.h"
}

// range add, range sum and min
struct Lazy {
	ll add; // no initializer: the tree must value-initialise tags
	explicit operator bool() const { return add != 0; }
	Lazy& operator+=(const Lazy& o) { add += o.add; return *this; }
};
struct Elm {
	ll v;
	void apply(const Lazy& z) { v += z.add; }
};
struct Sub {
	int s; ll sum, mn;
	static Sub from_elm(const Elm& e) { return {1, e.v, e.v}; }
	friend Sub operator+(const Sub& l, const Sub& r) {
		return {l.s + r.s, l.sum + r.sum, min(l.mn, r.mn)};
	}
	void apply(const Lazy& z) { sum += z.add * s, mn += z.add; }
};
using T = plain::BBSTSeq<Elm, Sub, Lazy>;
using P = plain::BBSTSeq<plain::Elm, plain::Sub, plain::Lazy>;

ll addOf(const Lazy& z) { return z.add; }
ll addOf(const plain::Lazy&) { return 0; }
// read-only (pending tags stay where they are): checks heights,
// balance and sizes; ids = inorder nodes, add = tags pending above n
template<class B> int check(typename B::Node n, vi& ids, vector<ll>* vals = 0, ll add = 0) {
	if (!n) return 0;
	ll z = add + addOf(n->z);
	int a = check<B>(n->c[0], ids, vals, z);
	ids.push_back(n.i);
	if constexpr (requires { n->n.v; }) vals->push_back(n->n.v + add);
	int b = check<B>(n->c[1], ids, vals, z);
	assert(abs(a - b) <= 1 && n->h == 1 + max(a, b));
	assert(n->s.s == 1 + B::gs(n->c[0]) + B::gs(n->c[1]));
	return n->h;
}

void testRich() {
	rep(it,0,300) {
		T::Node t; vector<ll> ref;
		int maxn = it % 3 == 0 ? 5 : 60;
		rep(op,0,400) {
			int k = rand() % 8, n = sz(ref);
			if (n >= maxn && k < 2) k = 2;
			if (n == 0 && k >= 2) k = rand() % 2;
			if (k == 0) {
				int pos = rand() % (n + 1); ll v = rand() % 100 - 50;
				t = T::insert_at(t, pos, Elm{v});
				ref.insert(ref.begin() + pos, v);
			} else if (k == 1) { // insert by split and merge_root
				int pos = rand() % (n + 1); ll v = rand() % 100 - 50;
				auto [a, b] = T::split(t, pos);
				T::Node x = T::make_node(Elm{v});
				ll d = rand() % 5; // may leave a tag on the single node
				x->apply(Lazy{d});
				t = T::merge_root(a, x, b);
				ref.insert(ref.begin() + pos, v + d);
			} else if (k == 2 || k == 3) {
				int pos = rand() % n;
				t = T::erase_at(t, pos);
				ref.erase(ref.begin() + pos);
			} else {
				int l = rand() % n, r = rand() % n;
				if (l > r) swap(l, r);
				r++;
				auto [a, bc] = T::split(t, l);
				auto [b, c] = T::split(bc, r - l);
				assert(T::gs(a) == l && T::gs(b) == r - l);
				if (k == 4) {
					ll v = rand() % 21 - 10;
					b->apply(Lazy{v});
					rep(i,l,r) ref[i] += v;
				} else if (k == 5) {
					assert(b->s.sum == accumulate(ref.begin() + l, ref.begin() + r, 0LL));
					assert(b->s.mn == *min_element(ref.begin() + l, ref.begin() + r));
				} else if (k == 6) { // move [l, r) to the back
					swap(b, c);
					rotate(ref.begin() + l, ref.begin() + r, ref.end());
				} else { // drop [l, r)
					T::clear(b); b = {};
					ref.erase(ref.begin() + l, ref.begin() + r);
				}
				t = T::merge(a, T::merge(b, c));
			}
			vi ids; vector<ll> vals; check<T>(t, ids, &vals);
			assert(vals == ref);
			assert(sz(T::bank) + sz(ref) == sz(T::N)); // no leaks
		}
		T::clear(t);
		assert(sz(T::bank) == sz(T::N));
	}
}

void testPlain() { // the node index stands in for the value
	rep(it,0,300) {
		P::Node t; vi ref;
		rep(op,0,400) {
			int k = rand() % 4, n = sz(ref);
			if (n == 0) k = 0;
			if (k == 0 || (k == 1 && n < 40)) {
				int pos = rand() % (n + 1);
				int id = P::bank.empty() ? sz(P::N) : P::bank.back().i;
				t = P::insert_at(t, pos, plain::Elm{});
				ref.insert(ref.begin() + pos, id);
			} else if (k == 1 || k == 2) {
				int pos = rand() % n;
				t = P::erase_at(t, pos);
				ref.erase(ref.begin() + pos);
			} else {
				int pos = rand() % (n + 1);
				auto [a, b] = P::split(t, pos);
				assert(P::gs(a) == pos);
				t = P::merge(b, a);
				rotate(ref.begin(), ref.begin() + pos, ref.end());
			}
			vi ids; check<P>(t, ids);
			assert(ids == ref);
		}
		P::clear(t);
		assert(sz(P::bank) == sz(P::N));
	}
}

// does f() throw out_of_range
template<class F> bool throws(F f) {
	try { f(); } catch (out_of_range&) { return 1; }
	return 0;
}
// positions out of range throw and leave the tree as it was
void testBounds() {
	T::Node t, e;
	rep(i,0,5) t = T::insert_at(t, i, Elm{i});
	t->apply(Lazy{7}); // a pending tag at the root
	assert(throws([&] { T::split(t, -1); }));
	assert(throws([&] { T::split(t, 6); }));
	assert(throws([&] { T::split(e, 1); }));
	assert(throws([&] { T::insert_at(t, -1, Elm{0}); }));
	assert(throws([&] { T::insert_at(t, 6, Elm{0}); }));
	assert(throws([&] { T::insert_at(e, 1, Elm{0}); }));
	assert(throws([&] { T::erase_at(t, -1); }));
	assert(throws([&] { T::erase_at(t, 5); }));
	assert(throws([&] { T::erase_at(e, 0); }));
	assert(sz(T::N) == 5 && T::bank.empty());
	vi ids; vector<ll> vals; check<T>(t, ids, &vals);
	assert(vals == (vector<ll>{7, 8, 9, 10, 11}));
	// the ends of the range are allowed
	assert(!throws([&] { auto [a, b] = T::split(t, 0); assert(!a); t = b; }));
	assert(!throws([&] { auto [a, b] = T::split(t, 5); assert(!b); t = a; }));
	assert(!throws([&] { auto [a, b] = T::split(e, 0); assert(!a && !b); }));
	assert(!throws([&] { t = T::insert_at(t, 5, Elm{1}); }));
	assert(!throws([&] { t = T::erase_at(t, 5); }));
	assert(!throws([&] { t = T::insert_at(t, 0, Elm{1}); }));
	assert(!throws([&] { t = T::erase_at(t, 0); }));
	ids.clear(), vals.clear(); check<T>(t, ids, &vals);
	assert(vals == (vector<ll>{7, 8, 9, 10, 11}));
	T::clear(t);
}

int main() {
	testBounds();
	srand(7);
	testRich();
	testPlain();
	// sorted inserts keep the tree balanced
	T::Node t;
	rep(i,0,200000) t = T::insert_at(t, i, Elm{i});
	assert(t->h <= 19 && t->s.s == 200000);
	cout << "Tests passed!" << endl;
}
