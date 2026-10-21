struct frac {
    ll up, down;

	frac norm(frac a){
		if(a.down < 0)return frac{a.up*-1,a.down};
		else return a;
	}
    frac operator+(const frac &other) {
        ll d = down * other.down;
        ll u = up * other.down + other.up * down;
        ll g = gcd(d, u);
        return norm(frac{u / g, d / g});
    }

	frac operator*(const frac &other){
		ll u = up*other.up;
		ll d = down*other.down;
		ll gc = gcd(d,u);
		return norm(frac{u/gc,d/gc});
	}
	frac operator-(const frac &other){
		return norm(*this + frac{-other.up,other.down});
	}

	frac operator/(const frac &other){
		return norm(*this * frac{other.down,other.up});
	}
 
    bool operator<(const frac &other) const {
        return up * other.down < other.up * down;
    }
	bool operator<=(const frac &other) const {
        return up * other.down <= other.up * down;
    }
};