export interface AppShowModalResult {
  confirm: boolean
  cancel: boolean
  content?: string
}

export interface AppShowModalOptions {
  title?: string
  content?: string
  showCancel?: boolean
  cancelText?: string
  confirmText?: string
  confirmColor?: string
  cancelColor?: string
  variant?: 'default' | 'agreement'
  editable?: boolean
  placeholderText?: string
  success?: (result: AppShowModalResult) => void
  fail?: (error: unknown) => void
  complete?: (result: AppShowModalResult | unknown) => void
}

export interface ResolvedAppShowModalOptions {
  title: string
  content: string
  showCancel: boolean
  cancelText: string
  confirmText: string
  confirmColor?: string
  cancelColor?: string
  variant: 'default' | 'agreement'
  editable: boolean
  placeholderText: string
}

export interface AppConfirmHostController {
  open: (options: ResolvedAppShowModalOptions) => Promise<AppShowModalResult>
}

let hostController: AppConfirmHostController | null = null

export function registerAppConfirmHost(controller: AppConfirmHostController | null) {
  hostController = controller
}

export function normalizeAppShowModalOptions(
  options: AppShowModalOptions = {}
): ResolvedAppShowModalOptions {
  return {
    title: options.title ?? '提示',
    content: options.content ?? '',
    showCancel: options.showCancel ?? true,
    cancelText: options.cancelText ?? '取消',
    confirmText: options.confirmText ?? '确定',
    confirmColor: options.confirmColor,
    cancelColor: options.cancelColor,
    variant: options.variant ?? 'default',
    editable: options.editable ?? false,
    placeholderText: options.placeholderText ?? '',
  }
}

function runComplete(options: AppShowModalOptions, payload: AppShowModalResult | unknown) {
  options.complete?.(payload)
}

export function showAppModal(options: AppShowModalOptions = {}) {
  // #ifdef MP-WEIXIN
  if (hostController && !options.editable) {
    return hostController
      .open(normalizeAppShowModalOptions(options))
      .then((result) => {
        options.success?.(result)
        runComplete(options, result)
        return result
      })
      .catch((error) => {
        options.fail?.(error)
        runComplete(options, error)
        throw error
      })
  }
  // #endif

  return uni.showModal(options as never)
}
