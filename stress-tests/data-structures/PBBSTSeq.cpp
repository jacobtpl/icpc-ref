#include "../utilities/template.h"

#include "../../content/data-structures/PBBST.h"
namespace plain { // Lazy, Elm and Sub as shipped
#include "../../content/data-structures/PBBSTSeq.h"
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
using T = plain::PBBSTSeq<Elm, Sub, Lazy>;
using P = plain::PBBSTSeq<plain::Elm, plain::Sub, plain::Lazy>;

// read-only (pending tags stay where they are): checks heights,
// balance, sizes and sums; add = tags pending above n
int check(T::Node n, vector<ll>& vals, ll add = 0) {
	if (!n) return 0;
	ll z = add + n->z.add;
	int a = check(n->c[0], vals, z);
	vals.push_back(n->n.v + add);
	int b = check(n->c[1], vals, z);
	assert(abs(a - b) <= 1 && n->h == 1 + max(a, b));
	assert(n->s.s == 1 + T::gs(n->c[0]) + T::gs(n->c[1]));
	ll sum = n->n.v, mn = n->n.v;
	for (T::Node x : n->c) if (x)
		sum += x->s.sum + n->z.add * x->s.s, mn = min(mn, x->s.mn + n->z.add);
	assert(n->s.sum == sum && n->s.mn == mn);
	return n->h;
}
int checkPlain(P::Node n) {
	if (!n) return 0;
	int a = checkPlain(n->c[0]), b = checkPlain(n->c[1]);
	assert(abs(a - b) <= 1 && n->h == 1 + max(a, b));
	assert(n->s.s == 1 + P::gs(n->c[0]) + P::gs(n->c[1]));
	return n->h;
}

// one random operation on t, which is consumed if made this step
void op(T::Node& t, vector<ll>& ref) {
	int k = rand() % 8, n = sz(ref);
	if (n >= 40 && k < 2) k = 2;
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
			b = T::clone(b), b->apply(Lazy{v});
			rep(i,l,r) ref[i] += v;
		} else if (k == 5) {
			assert(b->s.sum == accumulate(ref.begin() + l, ref.begin() + r, 0LL));
			assert(b->s.mn == *min_element(ref.begin() + l, ref.begin() + r));
		} else if (k == 6) { // move [l, r) to the back
			swap(b, c);
			rotate(ref.begin() + l, ref.begin() + r, ref.end());
		} else { // drop [l, r)
			b = {};
			ref.erase(ref.begin() + l, ref.begin() + r);
		}
		t = rand() % 2 ? T::merge(a, T::merge(b, c)) : T::merge(T::merge(a, b), c);
	}
}

void testVersions() {
	rep(it,0,150) {
		T::reset();
		vector<pair<T::Node, vector<ll>>> ver(1); // saved trees
		rep(v,0,60) {
			auto [t, ref] = ver[rand() % sz(ver)];
			if (rand() % 4 == 0) { // tag the whole tree
				ll d = rand() % 7 - 3;
				if (t) t = T::clone(t), t->apply(Lazy{d});
				for (ll& x : ref) x += d;
			}
			int ops = 1 + rand() % 3; // several without a step
			if (it % 10 == 0) ops = 20;
			rep(i,0,ops) {
				op(t, ref);
				vector<ll> vals; check(t, vals);
				assert(vals == ref);
			}
			ver.emplace_back(t, ref);
			T::step();
			if (v % 6 == 0 || v == 59) for (auto& [r, want] : ver) {
				vector<ll> vals; check(r, vals);
				assert(vals == want);
			}
		}
	}
	T::reset();
}

// does f() throw out_of_range
template<class F> bool throws(F f) {
	try { f(); } catch (out_of_range&) { return 1; }
	return 0;
}
// positions out of range throw and leave the tree as it was
void testBounds() {
	rep(saved,0,2) {
		T::reset();
		T::Node t, e;
		rep(i,0,5) t = T::insert_at(t, i, Elm{i});
		t->apply(Lazy{7}); // a pending tag at the root
		if (saved) T::step();
		assert(throws([&] { T::split(t, -1); }));
		assert(throws([&] { T::split(t, 6); }));
		assert(throws([&] { T::split(e, 1); }));
		assert(throws([&] { T::insert_at(t, -1, Elm{0}); }));
		assert(throws([&] { T::insert_at(t, 6, Elm{0}); }));
		assert(throws([&] { T::insert_at(e, 1, Elm{0}); }));
		assert(throws([&] { T::erase_at(t, -1); }));
		assert(throws([&] { T::erase_at(t, 5); }));
		assert(throws([&] { T::erase_at(e, 0); }));
		assert(sz(T::N) == 5);
		vector<ll> vals; check(t, vals);
		assert(vals == (vector<ll>{7, 8, 9, 10, 11}));
		// the ends of the range are allowed
		T::Node u = t;
		assert(!throws([&] { auto [a, b] = T::split(u, 0); assert(!a); u = b; }));
		assert(!throws([&] { auto [a, b] = T::split(u, 5); assert(!b); u = a; }));
		assert(!throws([&] { auto [a, b] = T::split(e, 0); assert(!a && !b); }));
		assert(!throws([&] { u = T::insert_at(u, 5, Elm{1}); }));
		assert(!throws([&] { u = T::insert_at(u, 0, Elm{2}); }));
		assert(!throws([&] { u = T::erase_at(u, 1); }));
		vals.clear(); check(u, vals);
		assert(vals == (vector<ll>{2, 8, 9, 10, 11, 1}));
		if (saved) { // t was saved by step(), so it is untouched
			vals.clear(); check(t, vals);
			assert(vals == (vector<ll>{7, 8, 9, 10, 11}));
		}
	}
	T::reset();
}

void testPlain() { // only sizes to compare
	rep(it,0,100) {
		P::reset();
		vector<pair<P::Node, int>> ver(1);
		rep(v,0,200) {
			auto [t, n] = ver[rand() % sz(ver)];
			int k = rand() % 3;
			if (n == 0) k = 0;
			if (k == 0) t = P::insert_at(t, rand() % (n + 1), plain::Elm{}), n++;
			else if (k == 1) t = P::erase_at(t, rand() % n), n--;
			else {
				int pos = rand() % (n + 1);
				auto [a, b] = P::split(t, pos);
				assert(P::gs(a) == pos && P::gs(b) == n - pos);
				t = P::merge(b, a);
			}
			ver.emplace_back(t, n);
			P::step();
		}
		for (auto [r, n] : ver) checkPlain(r), assert(P::gs(r) == n);
	}
	P::reset();
}

int main() {
	testBounds();
	srand(7);
	testVersions();
	testPlain();
	// sorted inserts keep the tree balanced; an operation on a
	// saved tree makes O(log N) nodes
	T::Node t;
	rep(i,0,200000) t = T::insert_at(t, i, Elm{i});
	assert(t->h <= 19 && t->s.s == 200000 && sz(T::N) == 200000);
	rep(i,0,1000) {
		T::step();
		int before = sz(T::N), pos = rand() % 200000;
		T::Node u = T::insert_at(t, pos, Elm{-1});
		assert(sz(T::N) - before <= 3 * 19);
		before = sz(T::N);
		auto [a, b] = T::split(u, pos);
		u = T::merge(a, b);
		assert(sz(T::N) - before <= 6 * 19);
		before = sz(T::N);
		u = T::erase_at(u, pos);
		assert(sz(T::N) - before <= 6 * 19);
		assert(u->s.sum == t->s.sum && u->s.s == 200000);
	}
	assert(t->s.sum == 199999LL * 200000 / 2);
	cout << "Tests passed!" << endl;
}
