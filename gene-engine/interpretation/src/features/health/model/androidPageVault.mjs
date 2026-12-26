// One authenticated snapshot per installation. No key material crosses the native bridge.
const alias = 'wayboooooki.pages.v1'
const slot = 'health-page-snapshot-v1'

export function createAndroidPageVault(android, storage) {
  const call = (object, method, ...args) => android.invoke(object, method, ...args)
  const bytes = value => call(android.newObject('java.lang.String', value), 'getBytes', 'UTF-8')
  const encode = value => call('android.util.Base64', 'encodeToString', value, 2)
  const decode = value => call('android.util.Base64', 'decode', value, 2)
  const key = create => {
    const store = call('java.security.KeyStore', 'getInstance', 'AndroidKeyStore')
    call(store, 'load', null, null)
    const found = call(store, 'getKey', alias, null)
    if (found) return found
    if (!create) throw new Error('PAGE_KEY_MISSING')
    const builder = android.newObject('android.security.keystore.KeyGenParameterSpec$Builder', alias, 3)
    call(builder, 'setBlockModes', ['GCM'])
    call(builder, 'setEncryptionPaddings', ['NoPadding'])
    call(builder, 'setKeySize', 256)
    const generator = call('javax.crypto.KeyGenerator', 'getInstance', 'AES', 'AndroidKeyStore')
    call(generator, 'init', call(builder, 'build'))
    return call(generator, 'generateKey')
  }
  const cipher = () => call('javax.crypto.Cipher', 'getInstance', 'AES/GCM/NoPadding')
  return {
    read(scope) {
      const value = storage.getStorageSync(slot)
      if (!value || typeof value !== 'string' || value.length > 300000) return null
      const [iv, body] = value.split('.')
      if (!body || iv.length !== 16) return null
      const reader = cipher()
      call(reader, 'init', 2, key(false), android.newObject('javax.crypto.spec.GCMParameterSpec', 128, decode(iv)))
      call(reader, 'updateAAD', bytes(scope))
      const plain = call(reader, 'doFinal', decode(body))
      if (!plain) throw new Error('PAGE_DECRYPT_FAILED')
      return call(android.newObject('java.lang.String', plain, 'UTF-8'), 'toString')
    },
    write(scope, json) {
      const writer = cipher()
      call(writer, 'init', 1, key(true))
      call(writer, 'updateAAD', bytes(scope))
      const body = encode(call(writer, 'doFinal', bytes(json)))
      const iv = encode(call(writer, 'getIV'))
      if (iv?.length !== 16 || !body) throw new Error('PAGE_ENCRYPT_FAILED')
      storage.setStorageSync(slot, iv + '.' + body)
    },
    clear() { storage.removeStorageSync(slot) },
  }
}

export function androidPageVault() {
  // #ifdef APP-PLUS
  if (typeof plus !== 'undefined' && plus.os?.name === 'Android' && plus.android?.invoke && typeof uni !== 'undefined') {
    return createAndroidPageVault(plus.android, uni)
  }
  // #endif
  return null
}
