type Bucket = 'gene' | 'category' | 'medical' | 'history' | 'reports' | 'profile'
type Account = { token: string; userInfo?: { userId?: number | string | null } | null }
export type MemberRead<T> = { value: T | null; fresh: boolean; valid(): boolean; save(value: T): void; drop(): void }
export const memberPages: {
  open<T>(user: Account, id: number | null | undefined, group: Bucket, variant?: string): MemberRead<T> | null
  invalidate(group: Bucket, member?: number | null): void
  clear(): void
  flush(): void
}
