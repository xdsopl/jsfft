/*
Fast Fourier Transform

Copyright 2025 Ahmet Inan <xdsopl@gmail.com>
*/

import Complex from './complex.mjs';

function cos(n, N) {
	return Math.cos(n * 2.0 * Math.PI / N);
}

function sin(n, N) {
	return Math.sin(n * 2.0 * Math.PI / N);
}

const COS_1_3 = cos(1, 3);
const SIN_1_3 = sin(1, 3);

function primeFactor(n) {
	for (let p = 5; p * p <= n; p += 2)
		if (n % p === 0)
			return p;
	return n;
}

export default class FastFourierTransform {
	constructor(length) {
		if (!Number.isInteger(length) || length < 1)
			throw new Error(`Transform length must be a positive integer, but was: ${length}`);
		let rest = length;
		for (const prime of [2, 3])
			while (rest % prime === 0)
				rest /= prime;
		let largest = 1;
		while (rest > 1) {
			largest = primeFactor(rest);
			while (rest % largest === 0)
				rest /= largest;
		}
		this.tinP = new Array(largest);
		for (let i = 0; i < largest; ++i)
			this.tinP[i] = new Complex();
		this.tf = new Array(length);
		for (let i = 0; i < length; ++i) {
			const x = -(2.0 * Math.PI * i) / length;
			const a = Math.cos(x);
			const b = Math.sin(x);
			this.tf[i] = new Complex(a, b);
		}
		this.tmpA = new Complex();
		this.tmpB = new Complex();
		this.tmpC = new Complex();
		this.tmpD = new Complex();
		this.tin0 = new Complex();
		this.tin1 = new Complex();
		this.tin2 = new Complex();
		this.tin3 = new Complex();
	}

	isPowerOfTwo(n) {
		return n > 0 && (n & (n - 1)) === 0;
	}

	isPowerOfFour(n) {
		return this.isPowerOfTwo(n) && (n & 0x55555555) !== 0;
	}

	dft2(out0, out1, in0, in1) {
		out0.copy(in0).add(in1);
		out1.copy(in0).sub(in1);
	}

	radix2(out, inp, O, I, N, S, F) {
		if (N === 2) {
			this.dft2(out[O], out[O + 1], inp[I], inp[I + S]);
		} else {
			const Q = N / 2;
			this.dit(out, inp, O, I, Q, 2 * S, F);
			this.dit(out, inp, O + Q, I + S, Q, 2 * S, F);
			for (let k0 = O, k1 = O + Q, l1 = 0; k0 < O + Q; ++k0, ++k1, l1 += S) {
				this.tin1.copy(this.tf[l1]);
				if (!F)
					this.tin1.conj();
				this.tin0.copy(out[k0]);
				this.tin1.mul(out[k1]);
				this.dft2(out[k0], out[k1], this.tin0, this.tin1);
			}
		}
	}

	fwd3(out0, out1, out2, in0, in1, in2) {
		this.tmpA.copy(in1).add(in2);
		this.tmpB.set(in1.imag - in2.imag, in2.real - in1.real);
		this.tmpC.copy(this.tmpA).scale(COS_1_3);
		this.tmpD.copy(this.tmpB).scale(SIN_1_3);
		out0.copy(in0).add(this.tmpA);
		out1.copy(in0).add(this.tmpC).add(this.tmpD);
		out2.copy(in0).add(this.tmpC).sub(this.tmpD);
	}

	radix3(out, inp, O, I, N, S, F) {
		if (N === 3) {
			if (F)
				this.fwd3(out[O], out[O + 1], out[O + 2],
					inp[I], inp[I + S], inp[I + 2 * S]);
			else
				this.fwd3(out[O], out[O + 2], out[O + 1],
					inp[I], inp[I + S], inp[I + 2 * S]);
		} else {
			const Q = N / 3;
			this.dit(out, inp, O, I, Q, 3 * S, F);
			this.dit(out, inp, O + Q, I + S, Q, 3 * S, F);
			this.dit(out, inp, O + 2 * Q, I + 2 * S, Q, 3 * S, F);
			for (let k0 = O, k1 = O + Q, k2 = O + 2 * Q, l1 = 0, l2 = 0;
					k0 < O + Q; ++k0, ++k1, ++k2, l1 += S, l2 += 2 * S) {
				this.tin1.copy(this.tf[l1]);
				this.tin2.copy(this.tf[l2]);
				if (!F) {
					this.tin1.conj();
					this.tin2.conj();
				}
				this.tin0.copy(out[k0]);
				this.tin1.mul(out[k1]);
				this.tin2.mul(out[k2]);
				if (F)
					this.fwd3(out[k0], out[k1], out[k2], this.tin0, this.tin1, this.tin2);
				else
					this.fwd3(out[k0], out[k2], out[k1], this.tin0, this.tin1, this.tin2);
			}
		}
	}

	fwd4(out0, out1, out2, out3, in0, in1, in2, in3) {
		this.tmpA.copy(in0).add(in2);
		this.tmpB.copy(in0).sub(in2);
		this.tmpC.copy(in1).add(in3);
		this.tmpD.set(in1.imag - in3.imag, in3.real - in1.real);
		out0.copy(this.tmpA).add(this.tmpC);
		out1.copy(this.tmpB).add(this.tmpD);
		out2.copy(this.tmpA).sub(this.tmpC);
		out3.copy(this.tmpB).sub(this.tmpD);
	}

	radix4(out, inp, O, I, N, S, F) {
		if (N === 4) {
			if (F)
				this.fwd4(out[O], out[O + 1], out[O + 2], out[O + 3],
					inp[I], inp[I + S], inp[I + 2 * S], inp[I + 3 * S]);
			else
				this.fwd4(out[O], out[O + 3], out[O + 2], out[O + 1],
					inp[I], inp[I + S], inp[I + 2 * S], inp[I + 3 * S]);
		} else {
			const Q = N / 4;
			this.radix4(out, inp, O, I, Q, 4 * S, F);
			this.radix4(out, inp, O + Q, I + S, Q, 4 * S, F);
			this.radix4(out, inp, O + 2 * Q, I + 2 * S, Q, 4 * S, F);
			this.radix4(out, inp, O + 3 * Q, I + 3 * S, Q, 4 * S, F);
			for (let k0 = O, k1 = O + Q, k2 = O + 2 * Q, k3 = O + 3 * Q, l1 = 0, l2 = 0, l3 = 0;
					k0 < O + Q; ++k0, ++k1, ++k2, ++k3, l1 += S, l2 += 2 * S, l3 += 3 * S) {
				this.tin1.copy(this.tf[l1]);
				this.tin2.copy(this.tf[l2]);
				this.tin3.copy(this.tf[l3]);
				if (!F) {
					this.tin1.conj();
					this.tin2.conj();
					this.tin3.conj();
				}
				this.tin0.copy(out[k0]);
				this.tin1.mul(out[k1]);
				this.tin2.mul(out[k2]);
				this.tin3.mul(out[k3]);
				if (F)
					this.fwd4(out[k0], out[k1], out[k2], out[k3], this.tin0, this.tin1, this.tin2, this.tin3);
				else
					this.fwd4(out[k0], out[k3], out[k2], out[k1], this.tin0, this.tin1, this.tin2, this.tin3);
			}
		}
	}

	dftP(out, O, Q, P, F) {
		const tf = this.tf, tin = this.tinP, L = tf.length;
		let real = tin[0].real, imag = tin[0].imag;
		for (let i = 1, j = P - 1; i < j; ++i, --j) {
			this.tmpA.copy(tin[i]).add(tin[j]);
			this.tmpB.set(tin[i].imag - tin[j].imag, tin[j].real - tin[i].real);
			tin[i].copy(this.tmpA);
			tin[j].copy(this.tmpB);
			real += this.tmpA.real;
			imag += this.tmpA.imag;
		}
		out[O].set(real, imag);
		for (let k = 1; k <= (P - 1) / 2; ++k) {
			let evenReal = tin[0].real, evenImag = tin[0].imag;
			let oddReal = 0, oddImag = 0;
			const step = L / P * k;
			for (let i = 1, j = P - 1, l = step; i < j; ++i, --j) {
				const cos = tf[l].real, sin = -tf[l].imag;
				evenReal += cos * tin[i].real;
				evenImag += cos * tin[i].imag;
				oddReal += sin * tin[j].real;
				oddImag += sin * tin[j].imag;
				l += step;
				if (l >= L)
					l -= L;
			}
			out[O + (F ? k : P - k) * Q].set(evenReal + oddReal, evenImag + oddImag);
			out[O + (F ? P - k : k) * Q].set(evenReal - oddReal, evenImag - oddImag);
		}
	}

	radixP(out, inp, O, I, N, S, P, F) {
		if (N === P) {
			for (let i = 0; i < P; ++i)
				this.tinP[i].copy(inp[I + i * S]);
			this.dftP(out, O, 1, P, F);
		} else {
			const Q = N / P;
			for (let i = 0; i < P; ++i)
				this.dit(out, inp, O + i * Q, I + i * S, Q, P * S, F);
			for (let k0 = O, l1 = 0; k0 < O + Q; ++k0, l1 += S) {
				this.tinP[0].copy(out[k0]);
				for (let i = 1; i < P; ++i) {
					this.tinP[i].copy(this.tf[i * l1]);
					if (!F)
						this.tinP[i].conj();
					this.tinP[i].mul(out[k0 + i * Q]);
				}
				this.dftP(out, k0, Q, P, F);
			}
		}
	}

	dit(out, inp, O, I, N, S, F) {
		if (N === 1)
			out[O].copy(inp[I]);
		else if (this.isPowerOfFour(N))
			this.radix4(out, inp, O, I, N, S, F);
		else if (N % 3 === 0)
			this.radix3(out, inp, O, I, N, S, F);
		else if (N % 2 === 0)
			this.radix2(out, inp, O, I, N, S, F);
		else
			this.radixP(out, inp, O, I, N, S, primeFactor(N), F);
	}

	forward(out, inp) {
		if (out === inp)
			throw new Error('Input and output must be different arrays');
		if (inp.length !== this.tf.length)
			throw new Error(`Input array length (${inp.length}) must be equal to Transform length (${this.tf.length})`);
		if (out.length !== this.tf.length)
			throw new Error(`Output array length (${out.length}) must be equal to Transform length (${this.tf.length})`);
		this.dit(out, inp, 0, 0, this.tf.length, 1, true);
	}

	backward(out, inp) {
		if (out === inp)
			throw new Error('Input and output must be different arrays');
		if (inp.length !== this.tf.length)
			throw new Error(`Input array length (${inp.length}) must be equal to Transform length (${this.tf.length})`);
		if (out.length !== this.tf.length)
			throw new Error(`Output array length (${out.length}) must be equal to Transform length (${this.tf.length})`);
		this.dit(out, inp, 0, 0, this.tf.length, 1, false);
	}
}
