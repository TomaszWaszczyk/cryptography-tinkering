import { ec as EC } from 'elliptic';

const ec = new EC('secp256k1');

// 1. Generate a new key pair
const keyPair = ec.genKeyPair();

// 2. Sign a message
const msg = 'Hello, world!';
const msgHash = keyPair.hash().update(msg).digest();
const signature = keyPair.sign(msgHash);
console.log('Signature:', signature.toDER('hex'));

// 3. Verify the signature
const isValid = keyPair.verify(msgHash, signature);
console.log('Is the signature valid?', isValid);
